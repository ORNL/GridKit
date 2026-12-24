/**
 * @file Hygov4Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the HYGOV4 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV4/Hygov4.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV4/Hygov4Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a HYGOV4 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Hygov4<scalar_type, index_type>::Hygov4(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Hygov4InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Hygov4<scalar_type, index_type>::~Hygov4()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Hygov4<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Hygov4<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Hygov4InternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Hygov4ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Hygov4SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the HYGOV4 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Hygov4<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Hygov4");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Uc_ < ZERO<RealT> && ZERO<RealT> < Uo_, "Uc must be negative and Uo positive");
        checks.check(At_ > ZERO<RealT> && head_dam_ > ZERO<RealT>, "At and the dam head must be positive");
        checks.check(Eps_ == ZERO<RealT>, "deadband hysteresis is not modeled; Eps must be zero");
        checks.check(db2_ == ZERO<RealT>, "gate backlash is not modeled; db2 must be zero");
        checks.check(Bgv0_ == ZERO<RealT> && Bgv1_ == ZERO<RealT> && Bgv2_ == ZERO<RealT> && Bgv3_ == ZERO<RealT> && Bgv4_ == ZERO<RealT> && Bgv5_ == ZERO<RealT> && Bmax_ == ZERO<RealT>, "the Kaplan blade servo is not modeled; Bgv and Bmax must be zero");
        checks.check(Gv0_ < Gv1_ && Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_, "Gv points must be strictly increasing");
        checks.check(Pgv0_ <= Pgv1_ && Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_, "Pgv points must be non-decreasing");
        checks.check(Pmin_ >= Gv0_ && (curve_on_ == ZERO<RealT> || Pmax_ <= Gv5_), "Pmin and Pmax must be within the Gv points");
        checks.check(ports_.out.template get<Hygov4SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Hygov4SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Hygov4SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Hygov4SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Hygov4SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Hygov4<scalar_type, index_type>::initialize()
      {
        const auto XP    = static_cast<size_t>(Hygov4InternalVariables::XP);
        const auto G     = static_cast<size_t>(Hygov4InternalVariables::G);
        const auto XR    = static_cast<size_t>(Hygov4InternalVariables::XR);
        const auto Q     = static_cast<size_t>(Hygov4InternalVariables::Q);
        const auto PGV   = static_cast<size_t>(Hygov4InternalVariables::PGV);
        const auto HEAD  = static_cast<size_t>(Hygov4InternalVariables::HEAD);
        const auto PMECH = static_cast<size_t>(Hygov4InternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Hygov4: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Hygov4SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Hygov4SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Hygov4: initial values must be finite\n";
          return 1;
        }

        const RealT head        = head_dam_;
        auto        power_error = [&](RealT gate)
        {
          const RealT flow = std::sqrt(head_dam_) * static_cast<RealT>(gatePower(static_cast<ScalarT>(gate)));
          return At_ * head_dam_ * (flow - Qnl_) - Dturb_ * omega * gate - this->toComponentBase(pmech);
        };

        ret = power_error(Pmin_) <= ZERO<RealT> && power_error(Pmax_) >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Hygov4: no gate position within the limits gives the initial mechanical power\n";
          return 1;
        }

        const RealT g   = bisect(Pmin_, Pmax_, power_error);
        const RealT pgv = static_cast<RealT>(gatePower(static_cast<ScalarT>(g)));
        const RealT q   = std::sqrt(head_dam_) * pgv;
        const RealT xr  = g;
        const RealT xp  = Tg_ * inverseClamp(ZERO<RealT>, Uc_, Uo_);
        const RealT wdb = Math::deadband1(freq_system_base_ * omega, -db1_, db1_) / freq_system_base_;

        y[XP]   = xp;
        y[G]    = g;
        y[XR]   = xr;
        y[Q]    = q;
        y[PGV]  = pgv;
        y[HEAD] = head;

        pref_set_ = this->toSystemBase(wdb + Rperm_ * g + xp - paux);
        if (auto port = ports_.in.template get<Hygov4SignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }

        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      /**
       * @brief Identify the differential variables
       */
      template <typename scalar_type, typename index_type>
      int Hygov4<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XP = static_cast<size_t>(Hygov4InternalVariables::XP);
        const auto G  = static_cast<size_t>(Hygov4InternalVariables::G);
        const auto XR = static_cast<size_t>(Hygov4InternalVariables::XR);
        const auto Q  = static_cast<size_t>(Hygov4InternalVariables::Q);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XP] = true;
        tag_[G]  = true;
        tag_[XR] = true;
        tag_[Q]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Hygov4<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Hygov4<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Hygov4ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Hygov4ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Hygov4ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Hygov4SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Hygov4SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Hygov4SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Hygov4<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Hygov4ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Hygov4ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Hygov4ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<Hygov4SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Hygov4SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Hygov4SignalInputs::paux>())
        {
          ws[PAUX] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Hygov4<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the internal residual
       *
       * The body is free of branches so sparse automatic differentiation sees a fixed structure.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[in] ws Signal values.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Hygov4<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XP    = static_cast<size_t>(Hygov4InternalVariables::XP);
        const auto G     = static_cast<size_t>(Hygov4InternalVariables::G);
        const auto XR    = static_cast<size_t>(Hygov4InternalVariables::XR);
        const auto Q     = static_cast<size_t>(Hygov4InternalVariables::Q);
        const auto PGV   = static_cast<size_t>(Hygov4InternalVariables::PGV);
        const auto HEAD  = static_cast<size_t>(Hygov4InternalVariables::HEAD);
        const auto PMECH = static_cast<size_t>(Hygov4InternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(Hygov4ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Hygov4ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Hygov4ExternalVariables::PAUX);

        const ScalarT xp    = y[XP];
        const ScalarT g     = y[G];
        const ScalarT xr    = y[XR];
        const ScalarT q     = y[Q];
        const ScalarT pgv   = y[PGV];
        const ScalarT head  = y[HEAD];
        const ScalarT pmech = y[PMECH];

        const ScalarT xp_dot = yp[XP];
        const ScalarT g_dot  = yp[G];
        const ScalarT xr_dot = yp[XR];
        const ScalarT q_dot  = yp[Q];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT wdb = Math::deadband1(freq_system_base_ * omega, -db1_, db1_) / freq_system_base_;
        const ScalarT err = pref + paux - wdb - Rperm_ * g - Rtemp_ * (g - xr);

        f[XP]    = -xp_dot + (err - xp) / Tp_;
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(xp / Tg_, Uc_, Uo_), Pmin_, Pmax_);
        f[XR]    = -xr_dot + (g - xr) / Tr_;
        f[Q]     = -q_dot + (head_dam_ - head) / Tw_;
        f[PGV]   = -pgv + gatePower(g);
        f[HEAD]  = -q * q + head * pgv * pgv;
        f[PMECH] = -this->toComponentBase(pmech) + At_ * head * (q - Qnl_) - Dturb_ * omega * g;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Invert the smooth clamp strictly inside its limits
       *
       * Used only by initialize().
       *
       * @param[in] value Smooth-clamp output strictly between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Hygov4<scalar_type, index_type>::RealT Hygov4<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Bisect a bracketed nondecreasing residual to machine rounding
       *
       * Used only by initialize().
       *
       * @param[in] a Lower endpoint.
       * @param[in] b Upper endpoint.
       * @param[in] residual Residual callable.
       * @return The endpoint with the smaller residual magnitude.
       */
      template <typename scalar_type, typename index_type>
      template <typename FuncT>
      typename Hygov4<scalar_type, index_type>::RealT Hygov4<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
      {
        while (true)
        {
          const RealT mid = std::midpoint(a, b);
          if (mid <= a || b <= mid)
          {
            break;
          }
          if (residual(mid) <= ZERO<RealT>)
          {
            a = mid;
          }
          else
          {
            b = mid;
          }
        }
        if (std::abs(residual(a)) <= std::abs(residual(b)))
        {
          return a;
        }
        return b;
      }

      /**
       * @brief Evaluate the gate-to-power curve
       *
       * Sums one smooth linear segment per pair of curve points. The identity curve continues past its last point.
       *
       * @param[in] gate Gate position.
       * @return Turbine power at nominal head on component base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Hygov4<scalar_type, index_type>::gatePower(ScalarT gate) const
      {
        return Pgv0_
               + Math::linseg(gate, Gv0_, Gv1_, Pgv1_ - Pgv0_)
               + Math::linseg(gate, Gv1_, Gv2_, Pgv2_ - Pgv1_)
               + Math::linseg(gate, Gv2_, Gv3_, Pgv3_ - Pgv2_)
               + Math::linseg(gate, Gv3_, Gv4_, Pgv4_ - Pgv3_)
               + Math::linseg(gate, Gv4_, Gv5_, Pgv5_ - Pgv4_)
               + (ONE<RealT> - curve_on_) * Math::ramp(gate - Gv5_);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Hygov4<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Hygov4");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Tg_     = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Uo_     = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_     = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        Rperm_  = reader.readReal(Params::Rperm).value_or(Rperm_);
        Rtemp_  = reader.readReal(Params::Rtemp).value_or(Rtemp_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tw_     = reader.readNonNegative(Params::Tw).value_or(Tw_);
        At_     = reader.readReal(Params::At).value_or(At_);
        Dturb_  = reader.readReal(Params::Dturb).value_or(Dturb_);
        Hdam_   = reader.readReal(Params::Hdam).value_or(Hdam_);
        Qnl_    = reader.readReal(Params::Qnl).value_or(Qnl_);
        db1_    = reader.readNonNegative(Params::db1).value_or(db1_);
        Eps_    = reader.readReal(Params::Eps).value_or(Eps_);
        db2_    = reader.readReal(Params::db2).value_or(db2_);
        Gv0_    = reader.readReal(Params::Gv0).value_or(Gv0_);
        Pgv0_   = reader.readReal(Params::Pgv0).value_or(Pgv0_);
        Gv1_    = reader.readReal(Params::Gv1).value_or(Gv1_);
        Pgv1_   = reader.readReal(Params::Pgv1).value_or(Pgv1_);
        Gv2_    = reader.readReal(Params::Gv2).value_or(Gv2_);
        Pgv2_   = reader.readReal(Params::Pgv2).value_or(Pgv2_);
        Gv3_    = reader.readReal(Params::Gv3).value_or(Gv3_);
        Pgv3_   = reader.readReal(Params::Pgv3).value_or(Pgv3_);
        Gv4_    = reader.readReal(Params::Gv4).value_or(Gv4_);
        Pgv4_   = reader.readReal(Params::Pgv4).value_or(Pgv4_);
        Gv5_    = reader.readReal(Params::Gv5).value_or(Gv5_);
        Pgv5_   = reader.readReal(Params::Pgv5).value_or(Pgv5_);
        Hdam1_  = reader.readReal(Params::Hdam1).value_or(Hdam1_);
        Bgv0_   = reader.readReal(Params::Bgv0).value_or(Bgv0_);
        Bgv1_   = reader.readReal(Params::Bgv1).value_or(Bgv1_);
        Bgv2_   = reader.readReal(Params::Bgv2).value_or(Bgv2_);
        Bgv3_   = reader.readReal(Params::Bgv3).value_or(Bgv3_);
        Bgv4_   = reader.readReal(Params::Bgv4).value_or(Bgv4_);
        Bgv5_   = reader.readReal(Params::Bgv5).value_or(Bgv5_);
        Bmax_   = reader.readReal(Params::Bmax).value_or(Bmax_);
        Tblade_ = reader.readReal(Params::Tblade).value_or(Tblade_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Hygov4<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Hygov4InternalVariables::PMECH)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(Hygov4InternalVariables::G)]; });
        monitor_->set(Variable::flow, [this]
                      { return y_.getData()[static_cast<size_t>(Hygov4InternalVariables::Q)]; });
        monitor_->set(Variable::head, [this]
                      { return y_.getData()[static_cast<size_t>(Hygov4InternalVariables::HEAD)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Hygov4<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Hygov4: Tg, Tp, Tr, and Tw below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Hygov4<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tg_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tr_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tg_ = std::max(Tg_, TIME_CONSTANT_MINIMUM);
        Tp_ = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tw_ = std::max(Tw_, TIME_CONSTANT_MINIMUM);

        head_dam_ = Hdam_;
        if (Hdam1_ > ZERO<RealT>)
        {
          head_dam_ = Hdam1_;
        }
        if (Gv0_ != ZERO<RealT> || Pgv0_ != ZERO<RealT> || Gv1_ != ZERO<RealT> || Pgv1_ != ZERO<RealT> || Gv2_ != ZERO<RealT> || Pgv2_ != ZERO<RealT> || Gv3_ != ZERO<RealT> || Pgv3_ != ZERO<RealT> || Gv4_ != ZERO<RealT> || Pgv4_ != ZERO<RealT> || Gv5_ != ZERO<RealT> || Pgv5_ != ZERO<RealT>)
        {
          curve_on_ = ONE<RealT>;
        }
        else
        {
          Gv1_  = static_cast<RealT>(0.2);
          Pgv1_ = static_cast<RealT>(0.2);
          Gv2_  = static_cast<RealT>(0.4);
          Pgv2_ = static_cast<RealT>(0.4);
          Gv3_  = static_cast<RealT>(0.6);
          Pgv3_ = static_cast<RealT>(0.6);
          Gv4_  = static_cast<RealT>(0.8);
          Pgv4_ = static_cast<RealT>(0.8);
          Gv5_  = static_cast<RealT>(1.0);
          Pgv5_ = static_cast<RealT>(1.0);
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
