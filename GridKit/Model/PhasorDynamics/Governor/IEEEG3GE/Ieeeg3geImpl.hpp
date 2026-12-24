/**
 * @file Ieeeg3geImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEEG3GE governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3GE/Ieeeg3ge.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3GE/Ieeeg3geData.hpp>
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
       * @brief Construct a IEEEG3GE governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieeeg3ge<scalar_type, index_type>::Ieeeg3ge(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ieeeg3geInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ieeeg3ge<scalar_type, index_type>::~Ieeeg3ge()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3ge<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3ge<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Ieeeg3geInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Ieeeg3geExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ieeeg3geSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the IEEEG3GE configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeeg3ge<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeeg3ge");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Uc_ < ZERO<RealT> && Uo_ > ZERO<RealT>, "Uc must be negative and Uo positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Kturb_ > ZERO<RealT> && Bturb_ > ZERO<RealT>, "Kturb and Bturb must be positive");
        checks.check(Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_ && Gv5_ < Gv6_, "Gv points must be strictly increasing");
        checks.check(Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_ && Pgv5_ <= Pgv6_, "Pgv points must be nondecreasing");
        checks.check(curve_on_ == ZERO<RealT> || Pgv1_ < Pgv6_, "Pgv6 must exceed Pgv1");
        checks.check(curve_on_ == ZERO<RealT> || (Gv1_ <= Pmin_ && Pmax_ <= Gv6_), "the gain curve must span Pmin and Pmax");
        checks.check(Eps_ == ZERO<RealT>, "deadband hysteresis Eps is not supported");
        checks.check(db2_ == ZERO<RealT>, "backlash db2 is not supported");
        checks.check(ports_.out.template get<Ieeeg3geSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Ieeeg3geSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ieeeg3geSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Ieeeg3geSignalInputs::pref>("pref");
        check_attached_signal.template operator()<Ieeeg3geSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3ge<scalar_type, index_type>::initialize()
      {
        const auto XT    = static_cast<size_t>(Ieeeg3geInternalVariables::XT);
        const auto XP    = static_cast<size_t>(Ieeeg3geInternalVariables::XP);
        const auto G     = static_cast<size_t>(Ieeeg3geInternalVariables::G);
        const auto XR    = static_cast<size_t>(Ieeeg3geInternalVariables::XR);
        const auto PGV   = static_cast<size_t>(Ieeeg3geInternalVariables::PGV);
        const auto PMECH = static_cast<size_t>(Ieeeg3geInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ieeeg3ge: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Ieeeg3geSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ieeeg3geSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Ieeeg3ge: initial values must be finite\n";
          return 1;
        }

        const RealT pgv = this->toComponentBase(pmech) / Kturb_;

        ret = curve_on_ == ZERO<RealT> || (pgv >= static_cast<RealT>(gatePower(static_cast<ScalarT>(Gv1_))) && pgv <= static_cast<RealT>(gatePower(static_cast<ScalarT>(Gv6_))));
        if (!ret)
        {
          Log::error() << "Ieeeg3ge: initial turbine power is outside the gain curve\n";
          return 1;
        }

        const RealT xt = pgv;
        const RealT g  = solveGate(pgv);

        ret = g >= Pmin_ && g <= Pmax_;
        if (!ret)
        {
          Log::error() << "Ieeeg3ge: initial gate position is outside the limits\n";
          return 1;
        }

        const RealT xr  = g;
        const RealT xp  = Tg_ * inverseClamp(ZERO<RealT>, Uc_, Uo_);
        const RealT wdb = Math::deadband1(freq_system_base_ * omega, -db1_, db1_) / freq_system_base_;

        y[XT]  = xt;
        y[XP]  = xp;
        y[G]   = g;
        y[XR]  = xr;
        y[PGV] = pgv;

        pref_set_ = this->toSystemBase(wdb + Rperm_ * g + xp - paux);
        if (auto port = ports_.in.template get<Ieeeg3geSignalInputs::pref>())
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
      int Ieeeg3ge<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XT = static_cast<size_t>(Ieeeg3geInternalVariables::XT);
        const auto XP = static_cast<size_t>(Ieeeg3geInternalVariables::XP);
        const auto G  = static_cast<size_t>(Ieeeg3geInternalVariables::G);
        const auto XR = static_cast<size_t>(Ieeeg3geInternalVariables::XR);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT] = true;
        tag_[XP] = true;
        tag_[G]  = true;
        tag_[XR] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3ge<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3ge<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Ieeeg3geExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Ieeeg3geExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Ieeeg3geExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ieeeg3geSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieeeg3geSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieeeg3geSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3ge<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Ieeeg3geExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Ieeeg3geExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Ieeeg3geExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<Ieeeg3geSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieeeg3geSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieeeg3geSignalInputs::paux>())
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
      const Model::VariableMonitorBase* Ieeeg3ge<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ieeeg3ge<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XT    = static_cast<size_t>(Ieeeg3geInternalVariables::XT);
        const auto XP    = static_cast<size_t>(Ieeeg3geInternalVariables::XP);
        const auto G     = static_cast<size_t>(Ieeeg3geInternalVariables::G);
        const auto XR    = static_cast<size_t>(Ieeeg3geInternalVariables::XR);
        const auto PGV   = static_cast<size_t>(Ieeeg3geInternalVariables::PGV);
        const auto PMECH = static_cast<size_t>(Ieeeg3geInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(Ieeeg3geExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Ieeeg3geExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Ieeeg3geExternalVariables::PAUX);

        const ScalarT xt    = y[XT];
        const ScalarT xp    = y[XP];
        const ScalarT g     = y[G];
        const ScalarT xr    = y[XR];
        const ScalarT pgv   = y[PGV];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot = yp[XT];
        const ScalarT xp_dot = yp[XP];
        const ScalarT g_dot  = yp[G];
        const ScalarT xr_dot = yp[XR];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT wdb = Math::deadband1(freq_system_base_ * omega, -db1_, db1_) / freq_system_base_;
        const ScalarT err = pref + paux - wdb - Rperm_ * g - Rtemp_ * (g - xr);

        f[XT]    = -xt_dot + (pgv - xt) / (Bturb_ * Tw_);
        f[XP]    = -xp_dot + (err - xp) / Tp_;
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(xp / Tg_, Uc_, Uo_), Pmin_, Pmax_);
        f[XR]    = -xr_dot + (g - xr) / Tr_;
        f[PGV]   = -pgv + gatePower(g);
        f[PMECH] = -this->toComponentBase(pmech) + Kturb_ * Math::leadlag(pgv, xt, Aturb_ * Tw_, Bturb_ * Tw_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the nonlinear gain curve
       *
       * Sum of five linear segments, or the identity when no curve is supplied.
       *
       * @param[in] gate Gate position.
       * @return Turbine power.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ieeeg3ge<scalar_type, index_type>::gatePower(ScalarT gate) const
      {
        const ScalarT curve = Pgv1_
                              + Math::linseg(gate, Gv1_, Gv2_, Pgv2_ - Pgv1_)
                              + Math::linseg(gate, Gv2_, Gv3_, Pgv3_ - Pgv2_)
                              + Math::linseg(gate, Gv3_, Gv4_, Pgv4_ - Pgv3_)
                              + Math::linseg(gate, Gv4_, Gv5_, Pgv5_ - Pgv4_)
                              + Math::linseg(gate, Gv5_, Gv6_, Pgv6_ - Pgv5_);
        return gate + curve_on_ * (curve - gate);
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
      typename Ieeeg3ge<scalar_type, index_type>::RealT Ieeeg3ge<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @brief Invert the nonlinear gain curve
       *
       * Used only by initialize().
       *
       * @param[in] power Turbine power within the range of the curve.
       * @return Gate position whose curve value equals @p power.
       */
      template <typename scalar_type, typename index_type>
      typename Ieeeg3ge<scalar_type, index_type>::RealT Ieeeg3ge<scalar_type, index_type>::solveGate(RealT power) const
      {
        if (curve_on_ == ZERO<RealT>)
        {
          return power;
        }
        return bisect(Gv1_, Gv6_, [this, power](RealT gate)
                      { return static_cast<RealT>(gatePower(static_cast<ScalarT>(gate))) - power; });
      }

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
      typename Ieeeg3ge<scalar_type, index_type>::RealT Ieeeg3ge<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3ge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ieeeg3ge");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tp_    = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Uo_    = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_    = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_  = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_  = reader.readReal(Params::Pmin).value_or(Pmin_);
        Rperm_ = reader.readReal(Params::Rperm).value_or(Rperm_);
        Rtemp_ = reader.readReal(Params::Rtemp).value_or(Rtemp_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tw_    = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Kturb_ = reader.readReal(Params::Kturb).value_or(Kturb_);
        Aturb_ = reader.readReal(Params::Aturb).value_or(Aturb_);
        Bturb_ = reader.readReal(Params::Bturb).value_or(Bturb_);
        db1_   = reader.readNonNegative(Params::db1).value_or(db1_);
        Eps_   = reader.readReal(Params::Eps).value_or(Eps_);
        db2_   = reader.readReal(Params::db2).value_or(db2_);
        Gv1_   = reader.readReal(Params::Gv1).value_or(Gv1_);
        Pgv1_  = reader.readReal(Params::Pgv1).value_or(Pgv1_);
        Gv2_   = reader.readReal(Params::Gv2).value_or(Gv2_);
        Pgv2_  = reader.readReal(Params::Pgv2).value_or(Pgv2_);
        Gv3_   = reader.readReal(Params::Gv3).value_or(Gv3_);
        Pgv3_  = reader.readReal(Params::Pgv3).value_or(Pgv3_);
        Gv4_   = reader.readReal(Params::Gv4).value_or(Gv4_);
        Pgv4_  = reader.readReal(Params::Pgv4).value_or(Pgv4_);
        Gv5_   = reader.readReal(Params::Gv5).value_or(Gv5_);
        Pgv5_  = reader.readReal(Params::Pgv5).value_or(Pgv5_);
        Gv6_   = reader.readReal(Params::Gv6).value_or(Gv6_);
        Pgv6_  = reader.readReal(Params::Pgv6).value_or(Pgv6_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3ge<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg3geInternalVariables::PMECH)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg3geInternalVariables::G)]; });
        monitor_->set(Variable::pilot, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg3geInternalVariables::XP)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3ge<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ieeeg3ge: Tg, Tp, Tr, and Tw below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3ge<scalar_type, index_type>::setDerivedParameters()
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

        const bool curve_supplied = Gv1_ != ZERO<RealT> || Gv2_ != ZERO<RealT> || Gv3_ != ZERO<RealT> || Gv4_ != ZERO<RealT> || Gv5_ != ZERO<RealT> || Gv6_ != ZERO<RealT>
                                    || Pgv1_ != ZERO<RealT> || Pgv2_ != ZERO<RealT> || Pgv3_ != ZERO<RealT> || Pgv4_ != ZERO<RealT> || Pgv5_ != ZERO<RealT> || Pgv6_ != ZERO<RealT>;
        if (curve_supplied)
        {
          curve_on_ = ONE<RealT>;
        }
        else
        {
          // Distinct points keep the masked segments finite
          Gv2_ = static_cast<RealT>(0.2);
          Gv3_ = static_cast<RealT>(0.4);
          Gv4_ = static_cast<RealT>(0.6);
          Gv5_ = static_cast<RealT>(0.8);
          Gv6_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
