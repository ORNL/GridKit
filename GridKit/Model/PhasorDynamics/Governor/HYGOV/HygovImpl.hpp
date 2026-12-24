/**
 * @file HygovImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the HYGOV governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <format>
#include <numeric>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/Hygov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/HygovData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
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
       * @brief Construct a HYGOV governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Hygov<scalar_type, index_type>::Hygov(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<HygovInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<HygovExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<HygovCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Hygov<scalar_type, index_type>::~Hygov()
      {
      }

      /**
       * @brief Set the component ID
       *
       * @param[in] component_id Identifier assigned by the system model.
       * @return int 0 on success.
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and wire the mechanical-power output
       *
       * Sizes the state, residual, and input buffers, initializes
       * the identity index maps, and points the assigned `pmech` node at the
       * mechanical-power coupling term. That node aliases HYGOV storage from
       * here on, which is how initialize() reads the machine value.
       * Repeated calls reuse the allocated vectors.
       *
       * @return int 0 on success.
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        w_.setToZero();

        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<HygovSignalOutputs::pmech>())
        {
          port.link(&h[PMECH], &h_indices[PMECH]);
        }

        return 0;
      }

      /**
       * @brief Validate the HYGOV configuration
       *
       * Checks static parameter relationships, the power-base domain,
       * gate-curve shape, gate-limit domain, the assigned mechanical-power
       * output, and attached external signals. Mechanical-power feasibility
       * is operating-point dependent and is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Hygov<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Hygov");

        const bool valid_component_base = std::isfinite(va_component_base_)
                                          && va_component_base_ > ZERO<RealT>;
        const bool valid_system_base = std::isfinite(va_system_base_)
                                       && va_system_base_ > ZERO<RealT>;
        checks.check(valid_component_base,
                     "component power base must be finite and positive");
        checks.check(valid_system_base,
                     "system power base must be finite and positive");
        if (valid_component_base && valid_system_base)
        {
          const RealT system_to_component = va_system_base_ / va_component_base_;
          const RealT component_to_system = va_component_base_ / va_system_base_;
          const bool  valid_base_ratios   = std::isfinite(system_to_component)
                                         && system_to_component > ZERO<RealT>
                                         && std::isfinite(component_to_system)
                                         && component_to_system > ZERO<RealT>;
          checks.check(valid_base_ratios,
                       "system/component power-base conversion ratios must be finite and positive");
        }

        checks.check(Rperm_ > ZERO<RealT>, "Rperm must be positive");
        checks.check(Rtemp_ > ZERO<RealT>, "Rtemp must be nonzero");
        checks.check(Tn_ >= ZERO<RealT>, "Tn must be non-negative");
        checks.check(Velm_ >= ZERO<RealT>, "Velm must be non-negative");
        checks.check(Gmin_ < Gmax_, "Gmin must be less than Gmax");
        checks.check(At_ > ZERO<RealT>, "At must be positive");
        checks.check(Dturb_ >= ZERO<RealT>, "Dturb must be non-negative");
        checks.check(db1_ >= ZERO<RealT>, "db1 must be non-negative");
        checks.check(Hdam_ > ZERO<RealT>, "Hdam must be positive");

        for (size_t i = 1; i < Gv_.size(); ++i)
        {
          checks.check(Gv_[i - 1] < Gv_[i], "Gv points must be strictly increasing");
          checks.check(Pgv_[i - 1] <= Pgv_[i], "Pgv points must be non-decreasing");
        }

        checks.check(ports_.out.template get<HygovSignalOutputs::pmech>().connected(),
                     "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /// Initialize from this device's operating point.
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Hygov: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* h = h_.getData();

        const ScalarT omegadb = Math::deadband1(ScalarT{speed_}, -db1_, db1_);
        const ScalarT droop   = this->toComponentBase(pref_ + paux_) - omegadb;
        const ScalarT gate{std::clamp(static_cast<RealT>(droop / Rperm_), Gmin_, Gmax_)};
        const ScalarT pgv = gatePower(gate);
        const ScalarT ef  = droop - Rperm_ * gate;
        const ScalarT fc  = ef / (Rtemp_ * Tr_);

        y[XN]      = omegadb;
        y[XF]      = ef;
        y[C]       = gate;
        y[G]       = gate;
        y[Q]       = std::sqrt(Hdam_) * pgv;
        y[OMEGADB] = omegadb;
        y[EF]      = ef;
        y[FC]      = fc;
        y[RC]      = Math::clamp(fc, -Velm_, Velm_);
        y[PGV]     = pgv;
        y[H]       = Hdam_;
        h[PMECH]   = pmech_;

        auto* w  = w_.getData();
        w[OMEGA] = speed_;
        w[PREF]  = pref_;
        w[PAUX]  = paux_;
        w_.setDataUpdated();
        y_.setDataUpdated();
        h_.setDataUpdated();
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
       *
       * The speed lead-lag state, the governor error filter, the desired
       * gate, the gate servo, and the turbine flow carry derivatives; every
       * other internal variable is algebraic.
       *
       * @return int 0 on success.
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XN] = true;
        tag_[XF] = true;
        tag_[C]  = true;
        tag_[G]  = true;
        tag_[Q]  = true;
        return 0;
      }

      /**
       * @brief Compute the absolute tolerance for each variable in the model
       *
       * All HYGOV variables are per-unit speeds, gates, flows, heads, and
       * powers of the same order, so their absolute and relative tolerance
       * have the same value.
       *
       * @param[in] rel_tol Solver relative tolerance.
       * @return int 0 on success.
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Map external variables and coupling terms to system indices
       *
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::setIndices()
      {
        w_indices_.setToConst(INVALID_INDEX<IdxT>);

        auto* w_indices = w_indices_.getData();

        if (auto speed_port = ports_.in.template get<HygovSignalInputs::speed>())
        {
          w_indices[OMEGA] = speed_port.signalVariableIndex();
        }
        if (auto pref_port = ports_.in.template get<HygovSignalInputs::pref>())
        {
          w_indices[PREF] = pref_port.signalVariableIndex();
        }
        if (auto paux_port = ports_.in.template get<HygovSignalInputs::paux>())
        {
          w_indices[PAUX] = paux_port.signalVariableIndex();
        }

        w_indices_.setDataUpdated();

        return 0;
      }

      /// Unconnected inputs retain their operating-point values.
      template <typename scalar_type, typename index_type>
      void Hygov<scalar_type, index_type>::gather()
      {
        auto* w = w_.getData();

        if (auto omega_port = ports_.in.template get<HygovSignalInputs::speed>())
        {
          w[OMEGA] = omega_port.readSignal();
        }
        if (auto pref_port = ports_.in.template get<HygovSignalInputs::pref>())
        {
          w[PREF] = pref_port.readSignal();
        }
        if (auto paux_port = ports_.in.template get<HygovSignalInputs::paux>())
        {
          w[PAUX] = paux_port.readSignal();
        }

        w_.setDataUpdated();
      }

      /**
       * @brief Residuals of system equations
       *
       * @return int 0 on success.
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::evaluateResidual()
      {
        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        const auto* w  = w_.getData();
        auto*       f  = f_.getData();
        auto*       h  = h_.getData();

        if (const int status = evaluateInternalResidual(y, yp, w, f); status != 0)
        {
          return status;
        }

        if (const int status = evaluateCouplingResidual(y, yp, w, h); status != 0)
        {
          return status;
        }

        f_.setDataUpdated();
        h_.setDataUpdated();

        return 0;
      }

      /**
       * @brief Access the monitor
       *
       * @return Monitor for this model, or nullptr when the model was
       *         constructed without data.
       */
      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Hygov<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Internal residual
       *
       * Evaluates the five governor states and the six algebraic rows
       * documented in the model README. The body is kept free of branches
       * and loops so that sparse automatic differentiation resolves a fixed
       * structure; the gate curve enters as a fixed sum of smooth linear
       * segments.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal variable derivatives.
       * @param[in] w External signal values on system base.
       * @param[out] f Internal residuals.
       * @return int 0 on success.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int
      Hygov<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xn      = y[XN];
        const ScalarT xf      = y[XF];
        const ScalarT c       = y[C];
        const ScalarT g       = y[G];
        const ScalarT q       = y[Q];
        const ScalarT omegadb = y[OMEGADB];
        const ScalarT ef      = y[EF];
        const ScalarT fc      = y[FC];
        const ScalarT rc      = y[RC];
        const ScalarT pgv     = y[PGV];
        const ScalarT head    = y[H];

        const ScalarT xn_dot = yp[XN];
        const ScalarT xf_dot = yp[XF];
        const ScalarT c_dot  = yp[C];
        const ScalarT g_dot  = yp[G];
        const ScalarT q_dot  = yp[Q];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = w[PREF];
        const ScalarT paux  = w[PAUX];

        const ScalarT yomega = Math::leadlag(omegadb, xn, Tn_, Tnp_);

        f[XN]      = -xn_dot + (omegadb - xn) / Tnp_;
        f[XF]      = -xf_dot + (ef - xf) / Tf_;
        f[C]       = -c_dot + Math::antiwindup(c, rc, Gmin_, Gmax_);
        f[G]       = -g_dot + (c - g) / Tg_;
        f[Q]       = -q_dot + (Hdam_ - head) / Tw_;
        f[OMEGADB] = -omegadb + Math::deadband1(omega, -db1_, db1_);
        f[EF]      = -ef + this->toComponentBase(pref + paux) - yomega - Rperm_ * c;
        f[FC]      = -Rtemp_ * fc + xf / Tr_ + (ef - xf) / Tf_;
        f[RC]      = -rc + Math::clamp(fc, -Velm_, Velm_);
        f[PGV]     = -pgv + gatePower(g);
        f[H]       = -q * q + head * pgv * pgv;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Hygov<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT* w,
          ScalarT*       h)
      {
        h[PMECH] = this->toSystemBase(At_ * y[H] * (y[Q] - Qnl_) - Dturb_ * w[OMEGA] * y[G]);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted optional parameters retain their documented defaults. Invalid
       * values throw std::invalid_argument. All-zero `Gv` and `Pgv` source
       * points select the identity gate curve.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Hygov<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using InitialValue = typename ModelDataT::InitialValues;
        const Model::InitialValueReader initial_values(data, "Hygov");
        pmech_ = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);

        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Hygov");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto trate = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*trate * static_cast<RealT>(1.0e6));
        }
        Rperm_  = reader.readReal(Params::Rperm).value_or(Rperm_);
        Rtemp_  = reader.readReal(Params::Rtemp).value_or(Rtemp_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tg_     = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Velm_   = reader.readReal(Params::Velm).value_or(Velm_);
        Gmax_   = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_   = reader.readReal(Params::Gmin).value_or(Gmin_);
        Tw_     = reader.readNonNegative(Params::Tw).value_or(Tw_);
        At_     = reader.readReal(Params::At).value_or(At_);
        Dturb_  = reader.readReal(Params::Dturb).value_or(Dturb_);
        Qnl_    = reader.readReal(Params::Qnl).value_or(Qnl_);
        Tn_     = reader.readReal(Params::Tn).value_or(Tn_);
        Tnp_    = reader.readNonNegative(Params::Tnp).value_or(Tnp_);
        db1_    = reader.readReal(Params::db1).value_or(db1_);
        db2_    = reader.readReal(Params::db2).value_or(db2_);
        Hdam_   = reader.readReal(Params::Hdam).value_or(Hdam_);
        Gv_[0]  = reader.readReal(Params::Gv0).value_or(Gv_[0]);
        Gv_[1]  = reader.readReal(Params::Gv1).value_or(Gv_[1]);
        Gv_[2]  = reader.readReal(Params::Gv2).value_or(Gv_[2]);
        Gv_[3]  = reader.readReal(Params::Gv3).value_or(Gv_[3]);
        Gv_[4]  = reader.readReal(Params::Gv4).value_or(Gv_[4]);
        Gv_[5]  = reader.readReal(Params::Gv5).value_or(Gv_[5]);
        Pgv_[0] = reader.readReal(Params::Pgv0).value_or(Pgv_[0]);
        Pgv_[1] = reader.readReal(Params::Pgv1).value_or(Pgv_[1]);
        Pgv_[2] = reader.readReal(Params::Pgv2).value_or(Pgv_[2]);
        Pgv_[3] = reader.readReal(Params::Pgv3).value_or(Pgv_[3]);
        Pgv_[4] = reader.readReal(Params::Pgv4).value_or(Pgv_[4]);
        Pgv_[5] = reader.readReal(Params::Pgv5).value_or(Pgv_[5]);

        if (db2_ != ZERO<RealT>)
        {
          Log::warning() << "Hygov: nonzero db2 requests mechanical backlash, "
                            "but backlash is not implemented and db2 is ignored\n";
        }

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       *
       * The mechanical-power output is published on the system base and the
       * remaining outputs on the component base, as documented in the model
       * README.
       */
      template <typename scalar_type, typename index_type>
      void Hygov<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(
            Variable::pmech,
            [this]
            {
              const auto* h = h_.getData();
              return h[PMECH];
            });
        monitor_->set(
            Variable::filter,
            [this]
            {
              const auto* y = y_.getData();
              return y[XF];
            });
        monitor_->set(
            Variable::desiredgate,
            [this]
            {
              const auto* y = y_.getData();
              return y[C];
            });
        monitor_->set(
            Variable::gate,
            [this]
            {
              const auto* y = y_.getData();
              return y[G];
            });
        monitor_->set(
            Variable::flow,
            [this]
            {
              const auto* y = y_.getData();
              return y[Q];
            });
        monitor_->set(
            Variable::head,
            [this]
            {
              const auto* y = y_.getData();
              return y[H];
            });
      }

      /**
       * @brief Static method to log time constant warnings
       *
       * @note Guarded by a static std::atomic<bool> flag so the warning is
       *       printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Hygov<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Hygov: Tr, Tf, Tg, Tw, and Tnp below "
                       << TIME_CONSTANT_MINIMUM
                       << " s are raised to preserve Hessenberg form\n";
      }

      /**
       * @brief Resolve the default gate curve and time constants.
       */
      template <typename scalar_type, typename index_type>
      void Hygov<scalar_type, index_type>::setDerivedParameters()
      {
        // Model data uses an all-exact-zero curve to mean "no curve supplied",
        // so this is an exact comparison by intent rather than a tolerance
        // test. Any nonzero point selects the given curve.
        auto is_nonzero = [](RealT value)
        { return value != ZERO<RealT>; };

        const bool curve_supplied =
            std::any_of(Gv_.begin(), Gv_.end(), is_nonzero)
            || std::any_of(Pgv_.begin(), Pgv_.end(), is_nonzero);
        if (!curve_supplied)
        {
          Gv_  = {ZERO<RealT>,
                  static_cast<RealT>(0.2),
                  static_cast<RealT>(0.4),
                  static_cast<RealT>(0.6),
                  static_cast<RealT>(0.8),
                  ONE<RealT>};
          Pgv_ = Gv_;
        }

        if (Tr_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM
            || Tg_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM
            || Tnp_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        // HYGOV residuals solve explicitly for the state derivatives to preserve
        // Hessenberg form. A zero time constant would instead require an implicit
        // residual formulation, so enforce a strictly positive lower bound.
        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Tg_  = std::max(Tg_, TIME_CONSTANT_MINIMUM);
        Tw_  = std::max(Tw_, TIME_CONSTANT_MINIMUM);
        Tnp_ = std::max(Tnp_, TIME_CONSTANT_MINIMUM);
      }

      /**
       * @brief Evaluate the nonlinear gate-to-power curve
       *
       * Sums the five smooth CommonMath linear segments spanned by the
       * `Gv`/`Pgv` points, so the same fixed expression serves the residual
       * and both scalar instantiations.
       *
       * @param[in] gate Gate position.
       * @return Turbine power at nominal head.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type
      Hygov<scalar_type, index_type>::gatePower(scalar_type gate) const
      {
        ScalarT retval = Pgv_[0]
                         + Math::linseg(gate, Gv_[0], Gv_[1], Pgv_[1] - Pgv_[0])
                         + Math::linseg(gate, Gv_[1], Gv_[2], Pgv_[2] - Pgv_[1])
                         + Math::linseg(gate, Gv_[2], Gv_[3], Pgv_[3] - Pgv_[2])
                         + Math::linseg(gate, Gv_[3], Gv_[4], Pgv_[4] - Pgv_[3])
                         + Math::linseg(gate, Gv_[4], Gv_[5], Pgv_[5] - Pgv_[4]);

        return retval;
      }

    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
