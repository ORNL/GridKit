/**
 * @file Esdc1aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESDC1A exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC1A/Esdc1a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC1A/Esdc1aData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Logger used for ESDC1A diagnostics.
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct an ESDC1A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esdc1a<scalar_type, index_type>::Esdc1a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Esdc1aInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Esdc1aExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Esdc1aCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      /**
       * @brief Destroy the ESDC1A exciter.
       */
      template <typename scalar_type, typename index_type>
      Esdc1a<scalar_type, index_type>::~Esdc1a()
      {
      }

      /**
       * @brief Set the component ID
       *
       * @param[in] component_id Identifier assigned by the system model.
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and wire the field-voltage output
       *
       * Sizes the state, residual, and input vectors, seeds the identity
       * index maps, and points an assigned `efd`
       * node at the field-voltage coupling term. That node aliases ESDC1A
       * storage from here on, which is how initialize() reads the seed a
       * machine model wrote. Repeated calls reuse the allocated vectors.
       *
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        w_.setToZero();

        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<Esdc1aSignalOutputs::efd>())
        {
          port.link(&h[EFD], &h_indices[EFD]);
        }

        return 0;
      }

      /**
       * @brief Validate the ESDC1A configuration
       *
       * Checks static parameter relationships, terminal-bus association, the
       * required field-voltage output, and attached external signals. Seed
       * feasibility is operating-point dependent and is checked by
       * initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esdc1a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esdc1a");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ <= Vrmax_, "Vrmin must be less than or equal to Vrmax");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3),
                     "UEL must be 0, 1, 2, or 3");

        // Model data uses an exact zero to mean "saturation bypassed", so
        // this is an exact comparison by intent rather than a tolerance test.
        const bool saturation_disabled =
            Se1_ == ZERO<RealT> && Se2_ == ZERO<RealT>;

        if (!saturation_disabled)
        {
          checks.check(E1_ > ZERO<RealT>, "E1 must be positive when saturation is enabled");
          checks.check(E2_ > ZERO<RealT>, "E2 must be positive when saturation is enabled");
          checks.check(Se1_ >= ZERO<RealT>, "Se1 must be non-negative when saturation is enabled");
          checks.check(Se2_ >= ZERO<RealT>, "Se2 must be non-negative when saturation is enabled");

          const bool sat_ordered = (E2_ > E1_ && Se2_ > Se1_) || (E2_ < E1_ && Se2_ < Se1_);
          checks.check(sat_ordered, "E1/E2 and Se1/Se2 must be ordered consistently");
        }

        if (!ports_.out.template get<Esdc1aSignalOutputs::efd>().connected())
        {
          checks.fail("required efd output signal is not assigned");
        }

        if (Spdmlt_ && !ports_.in.template get<Esdc1aSignalInputs::speed>().connected())
        {
          checks.fail("speed signal is required when Spdmlt is enabled");
        }

        // An attached port must resolve to writable signal storage. The
        // enumerator is a template argument, so each port names itself once.
        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /// Initialize from this device's operating point and bus voltages.
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Esdc1a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* h = h_.getData();

        const ScalarT vc = std::sqrt(bus_ports_.template get<ModelDataT::Buses::bus>()->Vr() * bus_ports_.template get<ModelDataT::Buses::bus>()->Vr() + bus_ports_.template get<ModelDataT::Buses::bus>()->Vi() * bus_ports_.template get<ModelDataT::Buses::bus>()->Vi());
        const ScalarT efdp{efd_ / (ONE<RealT> + spd_on_ * speed_)};
        const ScalarT se = SB_ * Math::qramp(efdp - SA_);

        Ke_eff_ = Ke_;
        if (Ke_ == ZERO<RealT>)
        {
          Ke_eff_ = (Vrmax_ / 10.0 - static_cast<RealT>(se)) / static_cast<RealT>(efdp);
        }

        const ScalarT vfe = Ke_eff_ * efdp + se;
        const ScalarT ev  = vref_ + vs_ + uel_on_ * vuel_ - vc;

        y[EFDP] = efdp;
        y[VC]   = vc;
        y[VR]   = std::clamp(static_cast<RealT>(vfe), Vrmin_, Vrmax_);
        y[VF]   = ZERO<RealT>;
        y[XLL]  = ev;
        y[EV]   = ev;
        y[VLL]  = ev;
        y[VHV]  = uel_on_ * ev + (ONE<RealT> - uel_on_) * Math::max(ev, vuel_);
        y[SE]   = se;
        y[VFE]  = vfe;
        h[EFD]  = efd_;

        auto* w  = w_.getData();
        w[OMEGA] = speed_;
        w[VREF]  = vref_;
        w[VS]    = vs_;
        w[VUEL]  = vuel_;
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
       * The field-voltage state, the voltage transducer, the regulator, the
       * stabilizing feedback, and the lead-lag state carry derivatives;
       * every other internal variable is algebraic.
       *
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFDP] = true;
        tag_[VC]   = true;
        tag_[VR]   = true;
        tag_[VF]   = true;
        tag_[XLL]  = true;
        return 0;
      }

      /**
       * @brief Compute the absolute tolerance for each variable in the model
       *
       * Every internal variable receives @p rel_tol as its absolute
       * tolerance.
       *
       * @param[in] rel_tol Solver relative tolerance.
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Map external variables and coupling terms to system indices
       *
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::setIndices()
      {
        w_indices_.setToConst(INVALID_INDEX<IdxT>);

        auto* w_indices = w_indices_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);

        if (auto speed_port = ports_.in.template get<Esdc1aSignalInputs::speed>())
        {
          w_indices[OMEGA] = speed_port.signalVariableIndex();
        }
        if (auto vref_port = ports_.in.template get<Esdc1aSignalInputs::vref>())
        {
          w_indices[VREF] = vref_port.signalVariableIndex();
        }
        if (auto vs_port = ports_.in.template get<Esdc1aSignalInputs::vs>())
        {
          w_indices[VS] = vs_port.signalVariableIndex();
        }
        if (auto vuel_port = ports_.in.template get<Esdc1aSignalInputs::vuel>())
        {
          w_indices[VUEL] = vuel_port.signalVariableIndex();
        }

        w_indices_.setDataUpdated();

        return 0;
      }

      /// Unconnected inputs retain the values set during initialization.
      template <typename scalar_type, typename index_type>
      void Esdc1a<scalar_type, index_type>::gather()
      {
        auto* w = w_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

        if (auto omega_port = ports_.in.template get<Esdc1aSignalInputs::speed>())
        {
          w[OMEGA] = omega_port.readSignal();
        }
        if (auto vref_port = ports_.in.template get<Esdc1aSignalInputs::vref>())
        {
          w[VREF] = vref_port.readSignal();
        }
        if (auto vs_port = ports_.in.template get<Esdc1aSignalInputs::vs>())
        {
          w[VS] = vs_port.readSignal();
        }
        if (auto vuel_port = ports_.in.template get<Esdc1aSignalInputs::vuel>())
        {
          w[VUEL] = vuel_port.readSignal();
        }

        w[VREAL] = bus->Vr();
        w[VIMAG] = bus->Vi();

        w_.setDataUpdated();
      }

      /**
       * @brief Residuals of system equations
       *
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::evaluateResidual()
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
      const Model::VariableMonitorBase* Esdc1a<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the ESDC1A internal residual.
       *
       * Evaluates the five exciter states and the five algebraic equations
       * documented in the model README. The body is kept free of branches
       * and loops so sparse automatic differentiation resolves a fixed
       * structure; the three selector decisions enter as multiplicative
       * masks set by setDerivedParameters().
       *
       * @param[in] y Internal variables in Esdc1aInternalVariables order.
       * @param[in] yp Internal derivatives in the same enum order.
       * @param[in] w Signal values in Esdc1aExternalVariables order.
       * @param[out] f Residuals in Esdc1aInternalVariables order.
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int
      Esdc1a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT efdp = y[EFDP];
        const ScalarT vc   = y[VC];
        const ScalarT vr   = y[VR];
        const ScalarT vf   = y[VF];
        const ScalarT xll  = y[XLL];
        const ScalarT ev   = y[EV];
        const ScalarT vll  = y[VLL];
        const ScalarT vhv  = y[VHV];
        const ScalarT se   = y[SE];
        const ScalarT vfe  = y[VFE];

        const ScalarT efdp_dot = yp[EFDP];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT vr_dot   = yp[VR];
        const ScalarT vf_dot   = yp[VF];
        const ScalarT xll_dot  = yp[XLL];

        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];

        const ScalarT vreal             = w[VREAL];
        const ScalarT vimag             = w[VIMAG];
        const ScalarT ec                = std::sqrt(vreal * vreal + vimag * vimag);
        const ScalarT ev_target         = vref + vs + uel_on_ * vuel - vc - vf;
        const ScalarT vfe_target        = Ke_eff_ * efdp + se;
        const ScalarT efdp_rate         = (vr - vfe) / Te_;
        const ScalarT limited_efdp_rate = (ONE<RealT> - lim_on_) * efdp_rate
                                          + lim_on_ * awmin(efdp, efdp_rate, ZERO<RealT>);

        f[EFDP] = -efdp_dot + limited_efdp_rate;
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[VR]   = -vr_dot + Math::antiwindup(vr, -vr + Ka_ * vhv, Vrmin_, Vrmax_) / Ta_;
        f[VF]   = -vf_dot + (-vf + Kf_ * limited_efdp_rate) / Tf1_;
        f[XLL]  = -xll_dot + (ev - xll) / Tb_;
        f[EV]   = -ev + ev_target;
        f[VLL]  = -vll + Math::leadlag(ev, xll, Tc_, Tb_);
        f[VHV]  = -vhv + uel_on_ * vll
                 + (ONE<RealT> - uel_on_) * Math::max(vll, vuel);
        f[SE]  = -se + SB_ * Math::qramp(efdp - SA_);
        f[VFE] = -vfe + vfe_target;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Esdc1a<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT* w,
          ScalarT*       h)
      {
        h[EFD] = (ONE<RealT> + spd_on_ * w[OMEGA]) * y[EFDP];

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative above a fixed lower bound
       *
       * Passes the unconstrained rate above the bound, admits restoring
       * motion from below it, and smoothly blocks outward motion.
       *
       * @param[in] x State limited from below.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] xmin Fixed lower bound on @p x.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type
      Esdc1a<scalar_type, index_type>::awmin(
          const ScalarT x,
          const ScalarT f,
          const RealT   xmin)
      {
        const ScalarT above = Math::above(x, xmin);

        return (above + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * No parameter is required; every parameter keeps the default
       * documented in the model README when omitted. A non-numeric or
       * non-finite real, a non-Boolean flag, a non-integer selector, or a
       * negative lag throws std::invalid_argument. Integer JSON values are
       * accepted for real parameters.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Esdc1a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using InitialValue = typename ModelDataT::InitialValues;
        const Model::InitialValueReader initial_values(data, "Esdc1a");
        efd_   = initial_values.readReal(InitialValue::efd).value_or(efd_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);

        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Esdc1a");

        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_     = reader.readReal(Params::Tc).value_or(Tc_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        Se1_    = reader.readReal(Params::Se1).value_or(Se1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        Se2_    = reader.readReal(Params::Se2).value_or(Se2_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        exclim_ = reader.readBool(Params::exclim).value_or(exclim_);
        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       *
       * Binds configured monitor keys to their corresponding internal
       * variables.
       */
      template <typename scalar_type, typename index_type>
      void Esdc1a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(
            Variable::efd,
            [this]
            {
              const auto* h = h_.getData();
              return h[EFD];
            });
        monitor_->set(
            Variable::vc,
            [this]
            {
              const auto* y = y_.getData();
              return y[VC];
            });
        monitor_->set(
            Variable::vr,
            [this]
            {
              const auto* y = y_.getData();
              return y[VR];
            });
        monitor_->set(
            Variable::vf,
            [this]
            {
              const auto* y = y_.getData();
              return y[VF];
            });
        monitor_->set(
            Variable::se,
            [this]
            {
              const auto* y = y_.getData();
              return y[SE];
            });
        monitor_->set(
            Variable::vfe,
            [this]
            {
              const auto* y = y_.getData();
              return y[VFE];
            });
      }

      /**
       * @brief Static method to log time constant warnings
       *
       * @note Guarded by a static std::atomic<bool> flag so the warning is
       *       printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esdc1a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esdc1a: Tr, Ta, Tb, Te, and Tf1 below "
                       << TIME_CONSTANT_MINIMUM
                       << " s are raised to that floor to keep the exciter lags well posed\n";
      }

      /**
       * @brief Resolve the parameter-derived constants and selector masks
       *
       * Raises the transducer, regulator, lead-lag, exciter, and feedback
       * lags to the well-posedness floor, fits the scaled-quadratic saturation
       * curve, and turns the three selectors into multiplicative masks. The
       * masks let the residual select signal routing without
       * parameter-dependent control flow, which keeps its structure fixed for
       * sparse automatic differentiation.
       */
      template <typename scalar_type, typename index_type>
      void Esdc1a<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM
            || Tb_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM
            || Tf1_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tb_  = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf1_ = std::max(Tf1_, TIME_CONSTANT_MINIMUM);

        spd_on_ = ZERO<RealT>;
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }

        uel_on_ = ZERO<RealT>;
        if (UEL_ >= static_cast<IdxT>(2))
        {
          uel_on_ = ONE<RealT>;
        }

        lim_on_ = ZERO<RealT>;
        if (exclim_)
        {
          lim_on_ = ONE<RealT>;
        }

        // A disabled or inconsistent saturation curve keeps the zero fit so
        // the coefficients stay finite; verify() reports inconsistent data.
        // The disabled test matches the verify() predicate exactly.
        const bool saturation_disabled =
            Se1_ == ZERO<RealT> && Se2_ == ZERO<RealT>;
        const bool sat_ordered = (E2_ > E1_ && Se2_ > Se1_) || (E2_ < E1_ && Se2_ < Se1_);
        const bool saturation_consistent =
            E1_ > ZERO<RealT> && E2_ > ZERO<RealT>
            && Se1_ >= ZERO<RealT> && Se2_ >= ZERO<RealT>
            && sat_ordered;
        if (saturation_disabled || !saturation_consistent)
        {
          SA_ = ZERO<RealT>;
          SB_ = ZERO<RealT>;
          return;
        }

        if (Se1_ == ZERO<RealT>)
        {
          const RealT dE = E2_ - E1_;
          SA_            = E1_;
          SB_            = Se2_ * E2_ / (dE * dE);
          return;
        }

        if (Se2_ == ZERO<RealT>)
        {
          const RealT dE = E1_ - E2_;
          SA_            = E2_;
          SB_            = Se1_ * E1_ / (dE * dE);
          return;
        }

        const RealT C = std::sqrt(Se2_ * E2_ / (Se1_ * E1_));
        SA_           = (C * E1_ - E2_) / (C - ONE<RealT>);
        SB_           = Se1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
