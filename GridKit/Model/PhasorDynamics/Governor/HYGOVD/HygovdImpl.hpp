/**
 * @file HygovdImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the HYGOVD governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOVD/Hygovd.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOVD/HygovdData.hpp>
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
       * @brief Construct a HYGOVD governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Hygovd<scalar_type, index_type>::Hygovd(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<HygovdInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Hygovd<scalar_type, index_type>::~Hygovd()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Hygovd<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Hygovd<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(HygovdInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<HygovdExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<HygovdSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the HYGOVD configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Hygovd<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Hygovd");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Rtemp_ > ZERO<RealT>, "Rtemp must be positive");
        checks.check(Gmin_ < Gmax_, "Gmin must be less than Gmax");
        checks.check(At_ > ZERO<RealT> && Hdam_ > ZERO<RealT>, "At and Hdam must be positive");
        checks.check(db2_ == ZERO<RealT>, "gate backlash is not modeled; db2 must be zero");
        checks.check(Gv0_ < Gv1_ && Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_, "Gv points must be strictly increasing");
        checks.check(Pgv0_ <= Pgv1_ && Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_ && rise_ > ZERO<RealT>, "Pgv points must be non-decreasing and Pgv5 must exceed Pgv0");
        checks.check(Gv0_ <= Gmin_ && Gmax_ <= Gv5_, "Gmin and Gmax must be within the Gv points");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must be nonpositive and dbH nonnegative");
        checks.check(ports_.out.template get<HygovdSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<HygovdSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<HygovdSignalInputs::speed>("speed");
        check_attached_signal.template operator()<HygovdSignalInputs::pref>("pref");
        check_attached_signal.template operator()<HygovdSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Hygovd<scalar_type, index_type>::initialize()
      {
        const auto XN    = static_cast<size_t>(HygovdInternalVariables::XN);
        const auto XF    = static_cast<size_t>(HygovdInternalVariables::XF);
        const auto C     = static_cast<size_t>(HygovdInternalVariables::C);
        const auto G     = static_cast<size_t>(HygovdInternalVariables::G);
        const auto Q     = static_cast<size_t>(HygovdInternalVariables::Q);
        const auto PGV   = static_cast<size_t>(HygovdInternalVariables::PGV);
        const auto HEAD  = static_cast<size_t>(HygovdInternalVariables::HEAD);
        const auto PMECH = static_cast<size_t>(HygovdInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Hygovd: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<HygovdSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<HygovdSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Hygovd: initial values must be finite\n";
          return 1;
        }

        ret = omega == ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Hygovd: initial speed deviation must be zero\n";
          return 1;
        }

        const RealT head        = Hdam_;
        auto        power_error = [&](RealT gate)
        {
          const RealT flow = std::sqrt(Hdam_) * static_cast<RealT>(gatePower(static_cast<ScalarT>(gate)));
          return At_ * Hdam_ * (flow - Qnl_) - this->toComponentBase(pmech);
        };

        // Rounding of the power at a gate limit
        const RealT rounding = static_cast<RealT>(100.0) * std::numeric_limits<RealT>::epsilon();

        ret = power_error(Gmin_) <= rounding && power_error(Gmax_) >= -rounding;
        if (!ret)
        {
          Log::error() << "Hygovd: no gate position within the limits gives the initial mechanical power\n";
          return 1;
        }

        const RealT g   = bisect(Gmin_, Gmax_, power_error);
        const RealT pgv = static_cast<RealT>(gatePower(static_cast<ScalarT>(g)));
        const RealT q   = std::sqrt(Hdam_) * pgv;
        const RealT c   = g;
        const RealT wh  = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        const RealT xn  = Math::deadband1(freq_system_base_ * wh, -freq_system_base_ * db1_, freq_system_base_ * db1_) / freq_system_base_;
        const RealT xf  = ZERO<RealT>;

        y[XN]   = xn;
        y[XF]   = xf;
        y[C]    = c;
        y[G]    = g;
        y[Q]    = q;
        y[PGV]  = pgv;
        y[HEAD] = head;

        pref_set_ = this->toSystemBase(xn + Rperm_ * c - paux);
        if (auto port = ports_.in.template get<HygovdSignalInputs::pref>())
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
      int Hygovd<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XN = static_cast<size_t>(HygovdInternalVariables::XN);
        const auto XF = static_cast<size_t>(HygovdInternalVariables::XF);
        const auto C  = static_cast<size_t>(HygovdInternalVariables::C);
        const auto G  = static_cast<size_t>(HygovdInternalVariables::G);
        const auto Q  = static_cast<size_t>(HygovdInternalVariables::Q);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XN] = true;
        tag_[XF] = true;
        tag_[C]  = true;
        tag_[G]  = true;
        tag_[Q]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Hygovd<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Hygovd<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(HygovdExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(HygovdExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(HygovdExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<HygovdSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<HygovdSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<HygovdSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Hygovd<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(HygovdExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(HygovdExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(HygovdExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<HygovdSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<HygovdSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<HygovdSignalInputs::paux>())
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
      const Model::VariableMonitorBase* Hygovd<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Hygovd<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XN    = static_cast<size_t>(HygovdInternalVariables::XN);
        const auto XF    = static_cast<size_t>(HygovdInternalVariables::XF);
        const auto C     = static_cast<size_t>(HygovdInternalVariables::C);
        const auto G     = static_cast<size_t>(HygovdInternalVariables::G);
        const auto Q     = static_cast<size_t>(HygovdInternalVariables::Q);
        const auto PGV   = static_cast<size_t>(HygovdInternalVariables::PGV);
        const auto HEAD  = static_cast<size_t>(HygovdInternalVariables::HEAD);
        const auto PMECH = static_cast<size_t>(HygovdInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(HygovdExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(HygovdExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(HygovdExternalVariables::PAUX);

        const ScalarT xn    = y[XN];
        const ScalarT xf    = y[XF];
        const ScalarT c     = y[C];
        const ScalarT g     = y[G];
        const ScalarT q     = y[Q];
        const ScalarT pgv   = y[PGV];
        const ScalarT head  = y[HEAD];
        const ScalarT pmech = y[PMECH];

        const ScalarT xn_dot = yp[XN];
        const ScalarT xf_dot = yp[XF];
        const ScalarT c_dot  = yp[C];
        const ScalarT g_dot  = yp[G];
        const ScalarT q_dot  = yp[Q];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT wh  = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        const ScalarT wdb = Math::deadband1(freq_system_base_ * wh, -freq_system_base_ * db1_, freq_system_base_ * db1_) / freq_system_base_;
        const ScalarT ef  = pref + paux - Math::leadlag(wdb, xn, Tn_, Tnp_) - Rperm_ * c;
        const ScalarT fc  = (xf / Tr_ + (ef - xf) / Tf_) / Rtemp_;

        f[XN]    = -xn_dot + (wdb - xn) / Tnp_;
        f[XF]    = -xf_dot + (ef - xf) / Tf_;
        f[C]     = -c_dot + Math::antiwindup(c, Math::clamp(fc, -Velm_, Velm_), Gmin_, Gmax_);
        f[G]     = -g_dot + (c - g) / Tg_;
        f[Q]     = -q_dot + (Hdam_ - head) / Tw_;
        f[PGV]   = -pgv + gatePower(g);
        f[HEAD]  = -q * q + head * pgv * pgv;
        f[PMECH] = -this->toComponentBase(pmech) + At_ * head * (q - Qnl_) - Dturb_ * omega * g;

        return 0;
      }

      //
      //  Private methods
      //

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
      typename Hygovd<scalar_type, index_type>::RealT Hygovd<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * Sums one smooth linear segment per pair of curve points.
       *
       * @param[in] gate Gate position.
       * @return Turbine power at nominal head on component base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Hygovd<scalar_type, index_type>::gatePower(ScalarT gate) const
      {
        return Pgv0_
               + Math::linseg(gate, Gv0_, Gv1_, Pgv1_ - Pgv0_)
               + Math::linseg(gate, Gv1_, Gv2_, Pgv2_ - Pgv1_)
               + Math::linseg(gate, Gv2_, Gv3_, Pgv3_ - Pgv2_)
               + Math::linseg(gate, Gv3_, Gv4_, Pgv4_ - Pgv3_)
               + Math::linseg(gate, Gv4_, Gv5_, Pgv5_ - Pgv4_);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Hygovd<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Hygovd");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Rperm_ = reader.readReal(Params::Rperm).value_or(Rperm_);
        Rtemp_ = reader.readReal(Params::Rtemp).value_or(Rtemp_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Velm_  = reader.readNonNegative(Params::Velm).value_or(Velm_);
        Gmax_  = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_  = reader.readReal(Params::Gmin).value_or(Gmin_);
        Tw_    = reader.readNonNegative(Params::Tw).value_or(Tw_);
        At_    = reader.readReal(Params::At).value_or(At_);
        Dturb_ = reader.readNonNegative(Params::Dturb).value_or(Dturb_);
        Qnl_   = reader.readReal(Params::Qnl).value_or(Qnl_);
        Tn_    = reader.readNonNegative(Params::Tn).value_or(Tn_);
        Tnp_   = reader.readNonNegative(Params::Tnp).value_or(Tnp_);
        db1_   = reader.readNonNegative(Params::db1).value_or(db1_);
        db2_   = reader.readReal(Params::db2).value_or(db2_);
        Hdam_  = reader.readReal(Params::Hdam).value_or(Hdam_);
        Gv0_   = reader.readReal(Params::Gv0).value_or(Gv0_);
        Gv1_   = reader.readReal(Params::Gv1).value_or(Gv1_);
        Gv2_   = reader.readReal(Params::Gv2).value_or(Gv2_);
        Gv3_   = reader.readReal(Params::Gv3).value_or(Gv3_);
        Gv4_   = reader.readReal(Params::Gv4).value_or(Gv4_);
        Gv5_   = reader.readReal(Params::Gv5).value_or(Gv5_);
        Pgv0_  = reader.readReal(Params::Pgv0).value_or(Pgv0_);
        Pgv1_  = reader.readReal(Params::Pgv1).value_or(Pgv1_);
        Pgv2_  = reader.readReal(Params::Pgv2).value_or(Pgv2_);
        Pgv3_  = reader.readReal(Params::Pgv3).value_or(Pgv3_);
        Pgv4_  = reader.readReal(Params::Pgv4).value_or(Pgv4_);
        Pgv5_  = reader.readReal(Params::Pgv5).value_or(Pgv5_);
        dbH_   = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_   = reader.readReal(Params::dbL).value_or(dbL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Hygovd<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(HygovdInternalVariables::PMECH)]; });
        monitor_->set(Variable::filter, [this]
                      { return y_.getData()[static_cast<size_t>(HygovdInternalVariables::XF)]; });
        monitor_->set(Variable::desiredgate, [this]
                      { return y_.getData()[static_cast<size_t>(HygovdInternalVariables::C)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(HygovdInternalVariables::G)]; });
        monitor_->set(Variable::flow, [this]
                      { return y_.getData()[static_cast<size_t>(HygovdInternalVariables::Q)]; });
        monitor_->set(Variable::head, [this]
                      { return y_.getData()[static_cast<size_t>(HygovdInternalVariables::HEAD)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Hygovd<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Hygovd: Tr, Tf, Tg, Tw, and Tnp below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Hygovd<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Tg_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM || Tnp_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Tg_  = std::max(Tg_, TIME_CONSTANT_MINIMUM);
        Tw_  = std::max(Tw_, TIME_CONSTANT_MINIMUM);
        Tnp_ = std::max(Tnp_, TIME_CONSTANT_MINIMUM);

        if (Gv0_ == ZERO<RealT> && Pgv0_ == ZERO<RealT> && Gv1_ == ZERO<RealT> && Pgv1_ == ZERO<RealT> && Gv2_ == ZERO<RealT> && Pgv2_ == ZERO<RealT> && Gv3_ == ZERO<RealT> && Pgv3_ == ZERO<RealT> && Gv4_ == ZERO<RealT> && Pgv4_ == ZERO<RealT> && Gv5_ == ZERO<RealT> && Pgv5_ == ZERO<RealT>)
        {
          Gv1_  = static_cast<RealT>(0.2);
          Pgv1_ = static_cast<RealT>(0.2);
          Gv2_  = static_cast<RealT>(0.4);
          Pgv2_ = static_cast<RealT>(0.4);
          Gv3_  = static_cast<RealT>(0.6);
          Pgv3_ = static_cast<RealT>(0.6);
          Gv4_  = static_cast<RealT>(0.8);
          Pgv4_ = static_cast<RealT>(0.8);
          Gv5_  = ONE<RealT>;
          Pgv5_ = ONE<RealT>;
        }
        rise_ = Pgv5_ - Pgv0_;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
