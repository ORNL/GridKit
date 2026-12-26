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
        : ComponentT(std::type_identity<Esdc1a>{}),
          monitor_(std::make_unique<MonitorT>(data))
      {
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
       * Sizes the state, residual, bus-interface, and signal-interface
       * buffers, seeds the identity index maps, and points an assigned `efd`
       * node at the internal field-voltage state. That node aliases ESDC1A
       * storage from here on, which is how initialize() reads the seed a
       * machine model wrote. Repeated calls reuse the allocated vectors.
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
       * required field-voltage output, and attached external signals. Seed
       * feasibility is operating-point dependent and is checked by
       * initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esdc1a<scalar_type, index_type>::verify() const
      {
        const ScalarT* p = p_.getData();

        const RealT Ka    = static_cast<RealT>(p[static_cast<size_t>(Esdc1aParameters::Ka)]);
        const RealT Vrmax = static_cast<RealT>(p[static_cast<size_t>(Esdc1aParameters::Vrmax)]);
        const RealT Vrmin = static_cast<RealT>(p[static_cast<size_t>(Esdc1aParameters::Vrmin)]);
        const RealT E1    = static_cast<RealT>(p[static_cast<size_t>(Esdc1aParameters::E1)]);
        const RealT Se1   = static_cast<RealT>(p[static_cast<size_t>(Esdc1aParameters::Se1)]);
        const RealT E2    = static_cast<RealT>(p[static_cast<size_t>(Esdc1aParameters::E2)]);
        const RealT Se2   = static_cast<RealT>(p[static_cast<size_t>(Esdc1aParameters::Se2)]);

        Model::ConfigurationChecks checks("Esdc1a");

        bus_ports_.verify(checks);

        checks.check(Ka > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin <= Vrmax, "Vrmin must be less than or equal to Vrmax");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3),
                     "UEL must be 0, 1, 2, or 3");

        // Model data uses an exact zero to mean "saturation bypassed", so
        // this is an exact comparison by intent rather than a tolerance test.
        const bool saturation_disabled =
            Se1 == ZERO<RealT> && Se2 == ZERO<RealT>;

        if (!saturation_disabled)
        {
          checks.check(E1 > ZERO<RealT>, "E1 must be positive when saturation is enabled");
          checks.check(E2 > ZERO<RealT>, "E2 must be positive when saturation is enabled");
          checks.check(Se1 >= ZERO<RealT>, "Se1 must be non-negative when saturation is enabled");
          checks.check(Se2 >= ZERO<RealT>, "Se2 must be non-negative when saturation is enabled");

          const bool sat_ordered = (E2 > E1 && Se2 > Se1) || (E2 < E1 && Se2 < Se1);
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

      /**
       * @brief Initialize ESDC1A from the field-voltage output
       *
       * Resolves the steady internal state and voltage reference while
       * preserving the seeded `efd`, latches attached Known inputs, and
       * publishes the reference to an attached `vref` signal.
       *
       * @warning IEEE Std 421.5-2016 states: “In some programs, if
       *          \f$K_{E}\f$ is entered as zero, \f$K_{E}\f$ is automatically
       *          calculated by the program to represent a self-excited shunt
       *          field and a trimmed rheostat as its initial condition.” GridKit
       *          preserves the configured \f$K_{E}\f$ and resolves
       *          \f$K_{E}^{\mathrm{eff}}\f$ using the PSS/E-compatible
       *          \f$V_R = V_R^{\max}/10 = 0.1 V_R^{\max}\f$ rule. The divisor
       *          10 is unitless and represents 10% of the maximum regulator
       *          output.
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::initialize()
      {
        const ScalarT* p = p_.getData();
        const ScalarT* d = p + Utilities::enum_size<Esdc1aParameters>();

        const RealT Ka    = static_cast<RealT>(p[static_cast<size_t>(Esdc1aParameters::Ka)]);
        const RealT Vrmax = static_cast<RealT>(p[static_cast<size_t>(Esdc1aParameters::Vrmax)]);
        const RealT Vrmin = static_cast<RealT>(p[static_cast<size_t>(Esdc1aParameters::Vrmin)]);
        const RealT Ke    = static_cast<RealT>(p[static_cast<size_t>(Esdc1aParameters::Ke)]);

        const RealT SA     = static_cast<RealT>(d[static_cast<size_t>(Esdc1aDerivedParameters::SA)]);
        const RealT SB     = static_cast<RealT>(d[static_cast<size_t>(Esdc1aDerivedParameters::SB)]);
        RealT       Ke_eff = static_cast<RealT>(d[static_cast<size_t>(Esdc1aDerivedParameters::Ke_eff)]);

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

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Esdc1a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        // The assigned efd node aliases this entry after allocate(). Its
        // seeded value remains untouched throughout initialization.
        const ScalarT efd0 = y[EFD];

        ScalarT omega0{ZERO<RealT>};
        if (auto omega_port = ports_.in.template get<Esdc1aSignalInputs::speed>())
        {
          omega0 = omega_port.readSignal();
        }

        ScalarT vs0{ZERO<RealT>};
        if (auto vs_port = ports_.in.template get<Esdc1aSignalInputs::vs>())
        {
          vs0 = vs_port.readSignal();
        }

        ScalarT vuel0{ZERO<RealT>};
        if (auto vuel_port = ports_.in.template get<Esdc1aSignalInputs::vuel>())
        {
          vuel0 = vuel_port.readSignal();
        }

        const ScalarT vc0 = std::sqrt(Vr() * Vr() + Vi() * Vi());

        ret = std::isfinite(static_cast<RealT>(efd0))
              && std::isfinite(static_cast<RealT>(vc0))
              && vc0 > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esdc1a: initial bus-voltage magnitude must be finite and positive, "
                          "and the field-voltage seed must be finite\n";
          return 1;
        }

        ret = std::isfinite(static_cast<RealT>(omega0))
              && std::isfinite(static_cast<RealT>(vs0))
              && std::isfinite(static_cast<RealT>(vuel0));
        if (!ret)
        {
          Log::error() << "Esdc1a: initial speed, stabilizer, and UEL inputs must be finite\n";
          return 1;
        }

        const ScalarT speed_multiplier = ONE<RealT> + spd_on_ * omega0;

        ret = std::isfinite(static_cast<RealT>(speed_multiplier))
              && speed_multiplier > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esdc1a: speed multiplier must be finite and positive at initialization\n";
          return 1;
        }

        const ScalarT efdp0 = efd0 / speed_multiplier;

        ret = !exclim_ || efdp0 >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esdc1a: initial Efd' is below its enabled zero limit\n";
          return 1;
        }

        const ScalarT se0 = SB * Math::qramp(efdp0 - SA);

        if (Ke == ZERO<RealT>)
        {
          Ke_eff = (Vrmax / 10.0 - static_cast<RealT>(se0))
                   / static_cast<RealT>(efdp0);
          p_.getData()[Utilities::enum_size<Esdc1aParameters>() + static_cast<size_t>(Esdc1aDerivedParameters::Ke_eff)] = Ke_eff;
        }

        const ScalarT vfe0 = Ke_eff * efdp0 + se0;
        const ScalarT vr0  = vfe0;
        const ScalarT vhv0 = vr0 / Ka;

        ret = vr0 >= Vrmin && vr0 <= Vrmax;
        if (!ret)
        {
          Log::error() << "Esdc1a: initialized VR is outside limits\n";
          return 1;
        }

        // An inactive high-value gate is seeded with the gate input, so the
        // residual reproduces VHV through the same smooth maximum. UEL modes
        // below 2 route VUEL through the gate; initializeParameters()
        // derives the uel_on_ blend mask from the same threshold.
        ScalarT vll0 = vhv0;
        if (UEL_ < static_cast<IdxT>(2))
        {
          const RealT gate_margin0 = static_cast<RealT>(vhv0 - vuel0);

          ret = gate_margin0 > ZERO<RealT>;
          if (!ret)
          {
            Log::error() << "Esdc1a: smooth high-value gate is active at initialization\n";
            return 1;
          }
          vll0 = vuel0 + inverseRamp(gate_margin0);
        }

        const ScalarT ev0   = vll0;
        const ScalarT xll0  = ev0;
        const ScalarT vref0 = ev0 + vc0 - vs0 - uel_on_ * vuel0;

        y[EFDP] = efdp0;
        y[VC]   = vc0;
        y[VR]   = vr0;
        y[VF]   = ZERO<RealT>;
        y[XLL]  = xll0;
        y[EV]   = ev0;
        y[VLL]  = vll0;
        y[VHV]  = vhv0;
        y[SE]   = se0;
        y[VFE]  = vfe0;
        y[EFD]  = efd0;

        omega_set_ = static_cast<RealT>(omega0);
        vref_set_  = static_cast<RealT>(vref0);
        vs_set_    = static_cast<RealT>(vs0);
        vuel_set_  = static_cast<RealT>(vuel0);

        if (auto vref_port = ports_.in.template get<Esdc1aSignalInputs::vref>())
        {
          vref_port.writeValue(vref_set_);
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
       * residual. An unattached input port falls back to the value latched
       * by initialize().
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

        ws[OMEGA] = omega_set_;
        ws[VREF]  = vref_set_;
        ws[VS]    = vs_set_;
        ws[VUEL]  = vuel_set_;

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

        evaluateInternalResidual(y, yp, wb, ws, p_.getData(), f);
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
          const ScalarT* p,
          ScalarT*       f) const
      {
        const ScalarT* d = p + Utilities::enum_size<Esdc1aParameters>();

        const ScalarT Tr    = p[static_cast<size_t>(Esdc1aParameters::Tr)];
        const ScalarT Ka    = p[static_cast<size_t>(Esdc1aParameters::Ka)];
        const ScalarT Ta    = p[static_cast<size_t>(Esdc1aParameters::Ta)];
        const ScalarT Tb    = p[static_cast<size_t>(Esdc1aParameters::Tb)];
        const ScalarT Tc    = p[static_cast<size_t>(Esdc1aParameters::Tc)];
        const ScalarT Vrmax = p[static_cast<size_t>(Esdc1aParameters::Vrmax)];
        const ScalarT Vrmin = p[static_cast<size_t>(Esdc1aParameters::Vrmin)];
        const ScalarT Te    = p[static_cast<size_t>(Esdc1aParameters::Te)];
        const ScalarT Kf    = p[static_cast<size_t>(Esdc1aParameters::Kf)];
        const ScalarT Tf1   = p[static_cast<size_t>(Esdc1aParameters::Tf1)];

        const ScalarT SA     = d[static_cast<size_t>(Esdc1aDerivedParameters::SA)];
        const ScalarT SB     = d[static_cast<size_t>(Esdc1aDerivedParameters::SB)];
        const ScalarT Ke_eff = d[static_cast<size_t>(Esdc1aDerivedParameters::Ke_eff)];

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
        const ScalarT vfe_target        = Ke_eff * efdp + se;
        const ScalarT efdp_rate         = (vr - vfe) / Te;
        const ScalarT limited_efdp_rate = (ONE<RealT> - lim_on_) * efdp_rate
                                          + lim_on_ * awmin(efdp, efdp_rate, ZERO<RealT>);

        f[EFDP] = -efdp_dot + limited_efdp_rate;
        f[VC]   = -vc_dot + (ec - vc) / Tr;
        f[VR]   = -vr_dot + Math::antiwindup(vr, -vr + Ka * vhv, Vrmin, Vrmax) / Ta;
        f[VF]   = -vf_dot + (-vf + Kf * limited_efdp_rate) / Tf1;
        f[XLL]  = -xll_dot + (ev - xll) / Tb;
        f[EV]   = -ev + ev_target;
        f[VLL]  = -vll + Math::leadlag(ev, xll, Tc, Tb);
        f[VHV]  = -vhv + uel_on_ * vll
                 + (ONE<RealT> - uel_on_) * Math::max(vll, vuel);
        f[SE]  = -se + SB * Math::qramp(efdp - SA);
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

        ScalarT* p = p_.getData();

        p[static_cast<size_t>(Params::Tr)]    = reader.readNonNegative(Params::Tr).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Ka)]    = reader.readReal(Params::Ka).value_or(40.0);
        p[static_cast<size_t>(Params::Ta)]    = reader.readNonNegative(Params::Ta).value_or(0.1);
        p[static_cast<size_t>(Params::Tb)]    = reader.readNonNegative(Params::Tb).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Tc)]    = reader.readReal(Params::Tc).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Vrmax)] = reader.readReal(Params::Vrmax).value_or(ONE<RealT>);
        p[static_cast<size_t>(Params::Vrmin)] = reader.readReal(Params::Vrmin).value_or(-ONE<RealT>);
        p[static_cast<size_t>(Params::Ke)]    = reader.readReal(Params::Ke).value_or(0.1);
        p[static_cast<size_t>(Params::Te)]    = reader.readNonNegative(Params::Te).value_or(0.5);
        p[static_cast<size_t>(Params::Kf)]    = reader.readReal(Params::Kf).value_or(0.05);
        p[static_cast<size_t>(Params::Tf1)]   = reader.readNonNegative(Params::Tf1).value_or(0.7);
        Spdmlt_                               = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);
        p[static_cast<size_t>(Params::E1)]    = reader.readReal(Params::E1).value_or(2.8);
        p[static_cast<size_t>(Params::Se1)]   = reader.readReal(Params::Se1).value_or(0.08);
        p[static_cast<size_t>(Params::E2)]    = reader.readReal(Params::E2).value_or(3.7);
        p[static_cast<size_t>(Params::Se2)]   = reader.readReal(Params::Se2).value_or(0.33);
        UEL_                                  = reader.readInteger(Params::UEL).value_or(UEL_);
        exclim_                               = reader.readBool(Params::exclim).value_or(exclim_);

        spd_on_ = static_cast<RealT>(Spdmlt_);
        uel_on_ = static_cast<RealT>(UEL_ >= static_cast<IdxT>(2));
        lim_on_ = static_cast<RealT>(exclim_);

        if (p[static_cast<size_t>(Esdc1aParameters::Tr)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(Esdc1aParameters::Ta)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(Esdc1aParameters::Tb)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(Esdc1aParameters::Te)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(Esdc1aParameters::Tf1)] < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        setDerivedParameters(p);
      }

      /**
       * @brief Raise the time constants to their minimum and compute the saturation curve
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline void Esdc1a<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
      {
        ScalarT* d = p + Utilities::enum_size<Esdc1aParameters>();

        const ScalarT minimum{TIME_CONSTANT_MINIMUM};
        p[static_cast<size_t>(Esdc1aParameters::Tr)]  = std::max(p[static_cast<size_t>(Esdc1aParameters::Tr)], minimum);
        p[static_cast<size_t>(Esdc1aParameters::Ta)]  = std::max(p[static_cast<size_t>(Esdc1aParameters::Ta)], minimum);
        p[static_cast<size_t>(Esdc1aParameters::Tb)]  = std::max(p[static_cast<size_t>(Esdc1aParameters::Tb)], minimum);
        p[static_cast<size_t>(Esdc1aParameters::Te)]  = std::max(p[static_cast<size_t>(Esdc1aParameters::Te)], minimum);
        p[static_cast<size_t>(Esdc1aParameters::Tf1)] = std::max(p[static_cast<size_t>(Esdc1aParameters::Tf1)], minimum);

        const ScalarT Ke  = p[static_cast<size_t>(Esdc1aParameters::Ke)];
        const ScalarT E1  = p[static_cast<size_t>(Esdc1aParameters::E1)];
        const ScalarT Se1 = p[static_cast<size_t>(Esdc1aParameters::Se1)];
        const ScalarT E2  = p[static_cast<size_t>(Esdc1aParameters::E2)];
        const ScalarT Se2 = p[static_cast<size_t>(Esdc1aParameters::Se2)];

        ScalarT SA{ZERO<RealT>};
        ScalarT SB{ZERO<RealT>};

        // A disabled or inconsistent saturation curve keeps zero coefficients;
        // verify() reports inconsistent data.
        const bool sat_ordered = (E2 > E1 && Se2 > Se1) || (E2 < E1 && Se2 < Se1);
        if (E1 > ZERO<RealT> && E2 > ZERO<RealT> && Se1 >= ZERO<RealT> && Se2 >= ZERO<RealT> && sat_ordered)
        {
          if (Se1 == ZERO<RealT>)
          {
            SA = E1;
            SB = Se2 * E2 / ((E2 - E1) * (E2 - E1));
          }
          else if (Se2 == ZERO<RealT>)
          {
            SA = E2;
            SB = Se1 * E1 / ((E1 - E2) * (E1 - E2));
          }
          else
          {
            const ScalarT C = std::sqrt(Se2 * E2 / (Se1 * E1));

            SA = (C * E1 - E2) / (C - ONE<RealT>);
            SB = Se1 * E1 / ((E1 - SA) * (E1 - SA));
          }
        }

        d[static_cast<size_t>(Esdc1aDerivedParameters::SA)] = SA;
        d[static_cast<size_t>(Esdc1aDerivedParameters::SB)] = SB;

        // A zero Ke selects the value derived in initialize()
        if (Ke != ZERO<RealT>)
        {
          d[static_cast<size_t>(Esdc1aDerivedParameters::Ke_eff)] = Ke;
        }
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
       * @brief Invert the smooth CommonMath ramp
       *
       * Initialization seeds the inactive high-value gate with the gate
       * *input*, so the residual reproduces the requested output through the
       * same smooth ramp it evaluates.
       *
       * @param[in] ramp_output Strictly positive requested ramp output.
       * @return The input the smooth ramp maps to the requested output.
       *
       * @pre @p ramp_output is finite and strictly positive.
       */
      template <typename scalar_type, typename index_type>
      typename Esdc1a<scalar_type, index_type>::RealT
      Esdc1a<scalar_type, index_type>::inverseRamp(RealT ramp_output) const
      {
        const RealT mu = Math::MU<RealT>;
        return ramp_output + std::log(-std::expm1(-mu * ramp_output)) / mu;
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
