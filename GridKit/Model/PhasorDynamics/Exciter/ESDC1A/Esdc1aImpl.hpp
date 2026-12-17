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
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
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
        if (!data.initial_values.empty())
        {
          setInitialValues(data);
        }
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esdc1aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      void Esdc1a<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
      {
        using InitialValue = typename ModelDataT::InitialValues;
        const Model::InitialValueReader initial_values(data, "Esdc1a");

        this->has_initial_values_ = false;
        efd_                      = initial_values.requireReal(InitialValue::efd);
        speed_                    = initial_values.requireReal(InitialValue::speed);
        vs_                       = initial_values.requireReal(InitialValue::vs);
        vuel_                     = initial_values.requireReal(InitialValue::vuel);
        vref_                     = initial_values.requireReal(InitialValue::vref);
        this->has_initial_values_ = true;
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
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esdc1aInternalVariables::EFD);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        wb_.resize(2);
        wb_.setToZero();

        const auto signal_size = Utilities::enum_size<Esdc1aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esdc1aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESDC1A configuration
       *
       * Checks static parameter relationships, terminal-bus association, the
       * required field-voltage output, and attached external signals.
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esdc1a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esdc1a");

        bus_ports_.verify(checks);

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
        auto check_attached_signal =
            [&]<Esdc1aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected()
              && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esdc1aSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Esdc1aSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esdc1aSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esdc1aSignalInputs::vuel>("vuel");

        return checks;
      }

      /// Solve the internal steady state at the supplied boundary values.
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::initialize()
      {
        if (!this->allocated_ || !this->verifyAndLog())
        {
          return 1;
        }
        if (!this->has_initial_values_)
        {
          Log::error() << "Esdc1a: missing initial values\n";
          return 1;
        }

        const auto    bus  = bus_ports_.template get<ModelDataT::Buses::bus>();
        const ScalarT vr   = bus->initialVr();
        const ScalarT vi   = bus->initialVi();
        const ScalarT wb[] = {vr, vi};
        using External     = Esdc1aExternalVariables;
        ScalarT ws[Utilities::enum_size<External>()]{};
        ws[static_cast<size_t>(External::OMEGA)] = speed_;
        ws[static_cast<size_t>(External::VREF)]  = vref_;
        ws[static_cast<size_t>(External::VS)]    = vs_;
        ws[static_cast<size_t>(External::VUEL)]  = vuel_;

        const ScalarT ec = std::sqrt(vr * vr + vi * vi);

        const RealT multiplier = ONE<RealT> + speed_ * spd_on_;
        if (!(ec > ZERO<RealT>) || !(multiplier > ZERO<RealT>) )
        {
          Log::error() << "Esdc1a: invalid voltage or speed multiplier\n";
          return 1;
        }
        const RealT efdp       = efd_ / multiplier;
        const RealT saturation = SB_ * Math::qramp(efdp - SA_);
        if (Ke_ == ZERO<RealT> && efdp == ZERO<RealT>)
        {
          Log::error() << "Esdc1a: automatic Ke requires nonzero field voltage\n";
          return 1;
        }
        Ke_eff_               = Ke_ == ZERO<RealT> ? (Vrmax_ / RealT{10} - saturation) / efdp : Ke_;
        const RealT regulator = regulatorVoltage(efdp);
        if (!std::isfinite(regulator) || regulator < Vrmin_ || regulator > Vrmax_)
        {
          Log::error() << "Esdc1a: regulator voltage outside [Vrmin, Vrmax]\n";
          return 1;
        }

        if (exclim_ && efdp < ZERO<RealT>)
        {
          Log::error() << "Esdc1a: negative field voltage with zero limit enabled\n";
          return 1;
        }
        const ScalarT ev  = vref_ + vs_ + uel_on_ * vuel_ - ec;
        const RealT   vhv = regulator / Ka_;
        using Internal    = Esdc1aInternalVariables;
        ScalarT y[Utilities::enum_size<Internal>()]{};
        y[static_cast<size_t>(Internal::EFDP)] = efdp;
        y[static_cast<size_t>(Internal::VC)]   = ec;
        y[static_cast<size_t>(Internal::VR)]   = regulator;
        y[static_cast<size_t>(Internal::VF)]   = 0;
        y[static_cast<size_t>(Internal::XLL)]  = ev;
        y[static_cast<size_t>(Internal::EV)]   = ev;
        y[static_cast<size_t>(Internal::VLL)]  = ev;
        y[static_cast<size_t>(Internal::VHV)]  = vhv;
        y[static_cast<size_t>(Internal::SE)]   = saturation;
        y[static_cast<size_t>(Internal::VFE)]  = regulator;
        y[static_cast<size_t>(Internal::EFD)]  = efd_;

        return this->finishInitialization(*this, y, wb, ws);
      }

      template <typename scalar_type, typename index_type>
      auto Esdc1a<scalar_type, index_type>::regulatorVoltage(RealT field) const -> RealT
      {
        return Ke_ == ZERO<RealT> ? Vrmax_ / RealT{10} : Ke_ * field + SB_ * Math::qramp(field - SA_);
      }

      template <typename scalar_type, typename index_type>
      template <class State>
      void Esdc1a<scalar_type, index_type>::steadyState(State& state) const
      {
        using V             = typename ModelDataT::InitialValues;
        const auto [vr, vi] = state.voltage();
        state.defaultInput(V::vs, 0.0);
        state.defaultInput(V::vuel, 0.0);
        state.requireConnection(V::efd);
        if (Spdmlt_)
          state.requireConnection(V::speed);
        state.defaultInput(V::speed, 0.0);
        const auto reference = [this](double vref, double vr, double vi, double efd, double speed, double vs, double vuel)
        {
          const auto field = efd / (1.0 + spd_on_ * speed);
          const auto ev    = vref + vs + uel_on_ * vuel - std::sqrt(vr * vr + vi * vi);
          const auto vhv   = uel_on_ * ev + (1.0 - uel_on_) * Math::max(ev, vuel);
          return vhv - regulatorVoltage(field) / Ka_;
        };
        state.add("reference", reference, V::vref, vr, vi, V::efd, V::speed, V::vs, V::vuel);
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
        const auto EFDP = static_cast<size_t>(Esdc1aInternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(Esdc1aInternalVariables::VC);
        const auto VR   = static_cast<size_t>(Esdc1aInternalVariables::VR);
        const auto VF   = static_cast<size_t>(Esdc1aInternalVariables::VF);
        const auto XLL  = static_cast<size_t>(Esdc1aInternalVariables::XLL);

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
       * @brief Set the system variable indices of the connected signal inputs
       *
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Esdc1aExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Esdc1aExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Esdc1aExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Esdc1aExternalVariables::VUEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto speed_port = ports_.in.template get<Esdc1aSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = speed_port.signalVariableIndex();
        }
        if (auto vref_port = ports_.in.template get<Esdc1aSignalInputs::vref>())
        {
          ws_indices_[VREF] = vref_port.signalVariableIndex();
        }
        if (auto vs_port = ports_.in.template get<Esdc1aSignalInputs::vs>())
        {
          ws_indices_[VS] = vs_port.signalVariableIndex();
        }
        if (auto vuel_port = ports_.in.template get<Esdc1aSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = vuel_port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Residuals of system equations
       *
       * Refreshes the bus and signal interface buffers and evaluates the
       * internal residual. ESDC1A injects no current, so there is no bus
       * residual. Unconnected inputs retain their supplied values.
       *
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Esdc1aExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Esdc1aExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Esdc1aExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Esdc1aExternalVariables::VUEL);

        auto* ws = ws_.getData();

        ws[OMEGA] = speed_;
        ws[VREF]  = vref_;
        ws[VS]    = vs_;
        ws[VUEL]  = vuel_;

        if (auto omega_port = ports_.in.template get<Esdc1aSignalInputs::speed>())
        {
          ws[OMEGA] = omega_port.readSignal();
        }
        if (auto vref_port = ports_.in.template get<Esdc1aSignalInputs::vref>())
        {
          ws[VREF] = vref_port.readSignal();
        }
        if (auto vs_port = ports_.in.template get<Esdc1aSignalInputs::vs>())
        {
          ws[VS] = vs_port.readSignal();
        }
        if (auto vuel_port = ports_.in.template get<Esdc1aSignalInputs::vuel>())
        {
          ws[VUEL] = vuel_port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();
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
       * Evaluates the five exciter states and the six algebraic equations
       * documented in the model README. The body is kept free of branches
       * and loops so sparse automatic differentiation resolves a fixed
       * structure; the three selector decisions enter as multiplicative
       * masks set by setDerivedParameters().
       *
       * @param[in] y Internal variables in Esdc1aInternalVariables order.
       * @param[in] yp Internal derivatives in the same enum order.
       * @param[in] wb Terminal-bus \f$(V_{\mathrm{r}},V_{\mathrm{i}})\f$
       *               voltage components.
       * @param[in] ws Signal values in Esdc1aExternalVariables order.
       * @param[out] f Residuals in Esdc1aInternalVariables order.
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int
      Esdc1a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFDP = static_cast<size_t>(Esdc1aInternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(Esdc1aInternalVariables::VC);
        const auto VR   = static_cast<size_t>(Esdc1aInternalVariables::VR);
        const auto VF   = static_cast<size_t>(Esdc1aInternalVariables::VF);
        const auto XLL  = static_cast<size_t>(Esdc1aInternalVariables::XLL);
        const auto EV   = static_cast<size_t>(Esdc1aInternalVariables::EV);
        const auto VLL  = static_cast<size_t>(Esdc1aInternalVariables::VLL);
        const auto VHV  = static_cast<size_t>(Esdc1aInternalVariables::VHV);
        const auto SE   = static_cast<size_t>(Esdc1aInternalVariables::SE);
        const auto VFE  = static_cast<size_t>(Esdc1aInternalVariables::VFE);
        const auto EFD  = static_cast<size_t>(Esdc1aInternalVariables::EFD);

        const auto OMEGA = static_cast<size_t>(Esdc1aExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Esdc1aExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Esdc1aExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Esdc1aExternalVariables::VUEL);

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
        const ScalarT efd  = y[EFD];

        const ScalarT efdp_dot = yp[EFDP];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT vr_dot   = yp[VR];
        const ScalarT vf_dot   = yp[VF];
        const ScalarT xll_dot  = yp[XLL];

        const ScalarT omega = ws[OMEGA];
        const ScalarT vref  = ws[VREF];
        const ScalarT vs    = ws[VS];
        const ScalarT vuel  = ws[VUEL];

        const ScalarT ec                = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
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
        f[EFD] = -efd + (ONE<RealT> + spd_on_ * omega) * efdp;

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
       * @brief Bind the monitorable variables to their internal states
       *
       * Binds configured monitor keys to their corresponding internal
       * variables.
       */
      template <typename scalar_type, typename index_type>
      void Esdc1a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc1aInternalVariables::EFD)]; });
        monitor_->set(Variable::vc, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc1aInternalVariables::VC)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc1aInternalVariables::VR)]; });
        monitor_->set(Variable::vf, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc1aInternalVariables::VF)]; });
        monitor_->set(Variable::se, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc1aInternalVariables::SE)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc1aInternalVariables::VFE)]; });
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

      /**
       * @brief Access the terminal-bus real voltage component.
       *
       * @return Reference to the bus variable.
       */
      template <typename scalar_type, typename index_type>
      scalar_type& Esdc1a<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      /**
       * @brief Access the terminal-bus imaginary voltage component.
       *
       * @return Reference to the bus variable.
       */
      template <typename scalar_type, typename index_type>
      scalar_type& Esdc1a<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
