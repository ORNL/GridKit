/**
 * @file Ieeet1Impl.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 *
 * @brief Definition of a IEEET1 Exciter.
 *
 */

#include <algorithm>
#include <atomic>
#include <format>
#include <iostream>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET1/Ieeet1.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET1/Ieeet1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Constructor for IEEET1 Exciter
       *
       * @param data  Data object to store parameters
       */
      template <typename scalar_type, typename index_type>
      Ieeet1<scalar_type, index_type>::Ieeet1(const ModelDataT& data)
        : ComponentT(std::type_identity<Ieeet1>{}),
          monitor_(std::make_unique<MonitorT>(data))
      {
        // Parse data struct into model
        this->initModelParams(data);

        initializeMonitor();

        // 9 Internal Variables
      }

      /**
       * @brief Destructor for IEEET1 Exciter
       */
      template <typename scalar_type, typename index_type>
      Ieeet1<scalar_type, index_type>::~Ieeet1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate memory for model
       *
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::allocate()
      {
        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_); // avoid compiler warnings

        tag_.resize(size);

        variable_indices_.resize(size);
        residual_indices_.resize(size);

        // Default variable and residual index mapping to local index
        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        // Resize bus data
        wb_.resize(2);

        // Resize signal variable data
        const auto signal_size = Utilities::enum_size<Ieeet1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        // Set output signals
        if (auto efd_port = ports_.out.template get<Ieeet1SignalOutputs::efd>())
        {
          efd_port.link(&y_.getData()[7], &(this->getVariableIndex(7)));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Verify parameter values and attached signal links
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeet1<scalar_type, index_type>::verify() const
      {
        const ScalarT* p = p_.getData();

        const RealT Ka    = static_cast<RealT>(p[static_cast<size_t>(Ieeet1Parameters::Ka)]);
        const RealT Vrmin = static_cast<RealT>(p[static_cast<size_t>(Ieeet1Parameters::Vrmin)]);
        const RealT Vrmax = static_cast<RealT>(p[static_cast<size_t>(Ieeet1Parameters::Vrmax)]);
        const RealT E1    = static_cast<RealT>(p[static_cast<size_t>(Ieeet1Parameters::E1)]);
        const RealT E2    = static_cast<RealT>(p[static_cast<size_t>(Ieeet1Parameters::E2)]);
        const RealT Se1   = static_cast<RealT>(p[static_cast<size_t>(Ieeet1Parameters::Se1)]);
        const RealT Se2   = static_cast<RealT>(p[static_cast<size_t>(Ieeet1Parameters::Se2)]);

        Model::ConfigurationChecks checks("Ieeet1");

        bus_ports_.verify(checks);

        checks.check(Ka > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin <= Vrmax, "Vrmin must be less than or equal to Vrmax");
        checks.check(Ispdlim_ == ZERO<RealT> || Ispdlim_ == ONE<RealT>,
                     "Ispdlim must be 0 or 1");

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

        auto check_attached_signal =
            [&]<Ieeet1SignalInputs input>(const char* name)
        {
          auto port = ports_.in.template get<input>();
          if (port.connected() && !port.linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ieeet1SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Ieeet1SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ieeet1SignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ieeet1SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ieeet1SignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialization of the Exciter
       *
       * Solves for a steady-state initial condition that satisfies
       * F(y, yp=0, t=0) = 0 exactly for every residual equation.
       *
       * Inputs:
       *   - EFD assigned by the generator.
       *   - Bus voltage, used to form the sensed terminal voltage magnitude.
       *   - Attached external signals (omega, V_S, V_UEL, V_OEL)
       *
       * Enabled saturation is included via ksat computed from efdp and SA, SB.
       * The resolved V_ref is written to an attached vref signal.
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
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::initialize()
      {
        const ScalarT* p = p_.getData();
        const ScalarT* d = p + Utilities::enum_size<Ieeet1Parameters>();

        const RealT Ka    = static_cast<RealT>(p[static_cast<size_t>(Ieeet1Parameters::Ka)]);
        const RealT Ke    = static_cast<RealT>(p[static_cast<size_t>(Ieeet1Parameters::Ke)]);
        const RealT Kf    = static_cast<RealT>(p[static_cast<size_t>(Ieeet1Parameters::Kf)]);
        const RealT Tf    = static_cast<RealT>(p[static_cast<size_t>(Ieeet1Parameters::Tf)]);
        const RealT Vrmax = static_cast<RealT>(p[static_cast<size_t>(Ieeet1Parameters::Vrmax)]);

        const RealT SA     = static_cast<RealT>(d[static_cast<size_t>(Ieeet1DerivedParameters::SA)]);
        const RealT SB     = static_cast<RealT>(d[static_cast<size_t>(Ieeet1DerivedParameters::SB)]);
        RealT       Ke_eff = static_cast<RealT>(d[static_cast<size_t>(Ieeet1DerivedParameters::Ke_eff)]);

        if (!this->verifyAndLog())
        {
          Log::error() << "Ieeet1: cannot initialize with invalid configuration\n";
          return 1;
        }

        // External Variables
        ScalarT efd0{0};
        auto*   y  = y_.getData();
        auto*   yp = yp_.getData();

        // Initial Efd set by generator
        // The exciter object has no way of knowing if the generator
        // has set the initial value for Efd.
        // TODO: Build protections in system initialization call to
        // ensure Efd is initialized externally before the exciter initializes
        // other variables.
        if (ports_.out.template get<Ieeet1SignalOutputs::efd>())
        {
          efd0 = y[7]; ///<- generator needs to be initialized first
        }

        // Setpoint members provide the defaults for unattached signals.
        auto read_signal = [&]<Ieeet1SignalInputs input>(const ScalarT& default_value) -> ScalarT
        {
          if (auto port = ports_.in.template get<input>())
          {
            return port.readSignal();
          }
          return default_value;
        };

        const ScalarT omega = read_signal.template operator()<Ieeet1SignalInputs::speed>(omega_set_);
        const ScalarT vs    = read_signal.template operator()<Ieeet1SignalInputs::vs>(vs_set_);
        const ScalarT vuel  = read_signal.template operator()<Ieeet1SignalInputs::vuel>(vuel_set_);
        const ScalarT voel  = read_signal.template operator()<Ieeet1SignalInputs::voel>(voel_set_);

        uel_on_ = ZERO<RealT>;
        if (ports_.in.template get<Ieeet1SignalInputs::vuel>())
        {
          uel_on_ = ONE<RealT>;
        }

        oel_on_ = ZERO<RealT>;
        if (ports_.in.template get<Ieeet1SignalInputs::voel>())
        {
          oel_on_ = ONE<RealT>;
        }

        // Terminal Voltage
        auto    bus   = bus_ports_.template get<ModelDataT::Buses::bus>();
        ScalarT vreal = bus->Vr();
        ScalarT vimag = bus->Vi();
        ScalarT Ec    = std::sqrt(vreal * vreal + vimag * vimag);

        ScalarT efdp = efd0 / (ONE<RealT> + omega * Ispdlim_);
        ScalarT ksat = SB * Math::qramp(efdp - SA);
        if (Ke == ZERO<RealT>)
        {
          Ke_eff = (Vrmax / 10.0 - static_cast<RealT>(ksat))
                   / static_cast<RealT>(efdp);
          if (!std::isfinite(Ke_eff))
          {
            Log::error() << "Ieeet1: derived effective Ke must be finite\n";
            return 1;
          }
          p_.getData()[Utilities::enum_size<Ieeet1Parameters>() + static_cast<size_t>(Ieeet1DerivedParameters::Ke_eff)] = Ke_eff;
          Log::misc() << "Ieeet1: Ke is zero so effective Ke is derived during initialization\n";
        }

        ScalarT ve  = ksat;
        ScalarT vr  = Ke_eff * efdp + ve;
        ScalarT vtr = vr / Ka;
        ScalarT vf{0};
        ScalarT vfx = (Kf / Tf) * efdp;

        const ScalarT vref = Ec + vtr + vf - vs - uel_on_ * vuel - oel_on_ * voel;

        y[0] = Ec;   // y0 - vts  - Sensed term volt
        y[1] = vr;   // y1 - vr   - Voltage reg
        y[2] = efdp; // y2 - efdp - Efd pre mult
        y[3] = vfx;  // y3 - vfx  - Exciter feedback
        y[4] = vtr;  // y4 - vtr  - Term Volt Err
        y[5] = vf;   // y5 - vf   - Feedback volt
        y[6] = ve;   // y6 - ve   - Excit. Cntrl Volt
        y[7] = efd0; // y7 - efd  - Efd
        y[8] = ksat; // y8 - ksat - Saturation

        for (IdxT i = 0; i < yp_.getSize(); ++i)
        {
          yp[i] = 0.0;
        }

        omega_set_ = static_cast<RealT>(omega);
        vref_set_  = static_cast<RealT>(vref);
        vs_set_    = static_cast<RealT>(vs);
        vuel_set_  = static_cast<RealT>(vuel);
        voel_set_  = static_cast<RealT>(voel);

        if (auto vref_port = ports_.in.template get<Ieeet1SignalInputs::vref>())
        {
          vref_port.writeValue(vref_set_);
        }

        y_.setDataUpdated();
        yp_.setDataUpdated();

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      /**
       * @brief  Identify differential variables.
       *
       * @return int 0
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::tagDifferentiable()
      {
        tag_[0] = true;  // y0 - vts  - Sensed term volt
        tag_[1] = true;  // y1 - vr   - Voltage reg
        tag_[2] = true;  // y2 - efdp - Efd pre mult
        tag_[3] = true;  // y3 - vfx  - Exciter feedback
        tag_[4] = false; // y4 - vtr  - Term Volt Err
        tag_[5] = false; // y5 - vf   - Feedback volt
        tag_[6] = false; // y6 - ve   - Excit. Cntrl Volt
        tag_[7] = false; // y7 - efd  - Efd
        tag_[8] = false; // y8 - ksat - Saturation

        return 0;
      }

      /**
       * @brief Compute the absolute tolerance for each variable in the model
       *
       * @param rel_tol The relative tolerance which can be used to pick the
       *        absolute tolerance.
       * @tparam scalar_type Scalar data type
       * @tparam index_type Index data type
       * @return int 0 if successful, non-zero otherwise.
       *
       * This represents a "noise" level close to zero for which pure relative
       * error cannot be used.
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Internal Residual
       *
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieeet1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          const ScalarT* p,
          ScalarT*       f) const
      {
        const ScalarT* d = p + Utilities::enum_size<Ieeet1Parameters>();

        const ScalarT Tr    = p[static_cast<size_t>(Ieeet1Parameters::Tr)];
        const ScalarT Ka    = p[static_cast<size_t>(Ieeet1Parameters::Ka)];
        const ScalarT Ta    = p[static_cast<size_t>(Ieeet1Parameters::Ta)];
        const ScalarT Te    = p[static_cast<size_t>(Ieeet1Parameters::Te)];
        const ScalarT Kf    = p[static_cast<size_t>(Ieeet1Parameters::Kf)];
        const ScalarT Tf    = p[static_cast<size_t>(Ieeet1Parameters::Tf)];
        const ScalarT Vrmin = p[static_cast<size_t>(Ieeet1Parameters::Vrmin)];
        const ScalarT Vrmax = p[static_cast<size_t>(Ieeet1Parameters::Vrmax)];

        const ScalarT SA     = d[static_cast<size_t>(Ieeet1DerivedParameters::SA)];
        const ScalarT SB     = d[static_cast<size_t>(Ieeet1DerivedParameters::SB)];
        const ScalarT Ke_eff = d[static_cast<size_t>(Ieeet1DerivedParameters::Ke_eff)];

        const auto OMEGA = static_cast<size_t>(Ieeet1ExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Ieeet1ExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Ieeet1ExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Ieeet1ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Ieeet1ExternalVariables::VOEL);

        // Read bus voltage components
        ScalarT vreal = wb[0];
        ScalarT vimag = wb[1];
        ScalarT Ec    = std::sqrt(vreal * vreal + vimag * vimag);

        // Read Internal Variables
        ScalarT vts  = y[0]; // y0 - Sensed term volt
        ScalarT vr   = y[1]; // y1 - Voltage reg
        ScalarT efdp = y[2]; // y2 - Efd pre mult
        ScalarT vfx  = y[3]; // y3 - Exciter feedback
        ScalarT vtr  = y[4]; // y4 - Term Volt Err
        ScalarT vf   = y[5]; // y5 - Feedback volt
        ScalarT ve   = y[6]; // y6 - Excit. Cntrl Volt
        ScalarT efd  = y[7]; // y7 - Efd
        ScalarT ksat = y[8]; // y8 - Saturation

        // Read Internal Derivatives
        ScalarT vts_dot  = yp[0];
        ScalarT vr_dot   = yp[1];
        ScalarT efdp_dot = yp[2];
        ScalarT vfx_dot  = yp[3];

        // Set signal variable aliases
        ScalarT omega = ws[OMEGA];
        ScalarT vref  = ws[VREF];
        ScalarT vs    = ws[VS];
        ScalarT vuel  = ws[VUEL];
        ScalarT voel  = ws[VOEL];

        // The 'pre-limit' derivative of Vr.
        ScalarT func = (-vr + Ka * vtr) / Ta;

        // Internal Differential Equations
        f[0] = -vts_dot + (Ec - vts) / Tr;
        f[1] = -vr_dot + Math::antiwindup(vr, func, Vrmin, Vrmax);
        f[2] = -efdp_dot + (vr - ve - Ke_eff * efdp) / Te;
        f[3] = -vfx_dot + vf / Tf;

        // Internal Algebraic Equations
        f[4] = -vts + vref + vs + uel_on_ * vuel + oel_on_ * voel - vtr - vf;
        f[5] = -Tf * (vf + vfx) + Kf * efdp;
        f[6] = -ve + ksat;
        f[7] = -efd + efdp + omega * efdp * Ispdlim_;
        f[8] = -ksat + SB * Math::qramp(efdp - SA);

        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       *
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Ieeet1ExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Ieeet1ExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Ieeet1ExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Ieeet1ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Ieeet1ExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto speed_port = ports_.in.template get<Ieeet1SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = speed_port.signalVariableIndex();
        }
        if (auto vref_port = ports_.in.template get<Ieeet1SignalInputs::vref>())
        {
          ws_indices_[VREF] = vref_port.signalVariableIndex();
        }
        if (auto vs_port = ports_.in.template get<Ieeet1SignalInputs::vs>())
        {
          ws_indices_[VS] = vs_port.signalVariableIndex();
        }
        if (auto vuel_port = ports_.in.template get<Ieeet1SignalInputs::vuel>())
        {
          ws_indices_[VUEL] = vuel_port.signalVariableIndex();
        }
        if (auto voel_port = ports_.in.template get<Ieeet1SignalInputs::voel>())
        {
          ws_indices_[VOEL] = voel_port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Residual evaluation
       *
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Ieeet1ExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Ieeet1ExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Ieeet1ExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Ieeet1ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Ieeet1ExternalVariables::VOEL);

        auto* ws = ws_.getData();

        // Attached signals are read live; unattached ones keep the latched value.
        ws[OMEGA] = omega_set_;
        ws[VREF]  = vref_set_;
        ws[VS]    = vs_set_;
        ws[VUEL]  = vuel_set_;
        ws[VOEL]  = voel_set_;

        if (auto speed_port = ports_.in.template get<Ieeet1SignalInputs::speed>())
        {
          ws[OMEGA] = speed_port.readSignal();
        }
        if (auto vref_port = ports_.in.template get<Ieeet1SignalInputs::vref>())
        {
          ws[VREF] = vref_port.readSignal();
        }
        if (auto vs_port = ports_.in.template get<Ieeet1SignalInputs::vs>())
        {
          ws[VS] = vs_port.readSignal();
        }
        if (auto vuel_port = ports_.in.template get<Ieeet1SignalInputs::vuel>())
        {
          ws[VUEL] = vuel_port.readSignal();
        }
        if (auto voel_port = ports_.in.template get<Ieeet1SignalInputs::voel>())
        {
          ws[VOEL] = voel_port.readSignal();
        }

        // Bus voltages
        auto* wb  = wb_.getData();
        auto  bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        wb[0]     = bus->Vr();
        wb[1]     = bus->Vi();

        // Residual evaluation
        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();
        evaluateInternalResidual(y, yp, wb, ws, p_.getData(), f);

        f_.setDataUpdated();

        return 0;
      }

      /**
       * @brief Initialization Exciter Parameters from data structure
       */
      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::initModelParams(const ModelDataT& data)
      {
        using Parameter = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ieeet1");

        ScalarT* p = p_.getData();

        p[static_cast<size_t>(Parameter::Tr)]    = reader.readNonNegative(Parameter::Tr).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::Ka)]    = reader.readReal(Parameter::Ka).value_or(50.0);
        p[static_cast<size_t>(Parameter::Ta)]    = reader.readNonNegative(Parameter::Ta).value_or(0.04);
        p[static_cast<size_t>(Parameter::Ke)]    = reader.readReal(Parameter::Ke).value_or(-0.06);
        p[static_cast<size_t>(Parameter::Te)]    = reader.readNonNegative(Parameter::Te).value_or(0.6);
        p[static_cast<size_t>(Parameter::Kf)]    = reader.readReal(Parameter::Kf).value_or(0.09);
        p[static_cast<size_t>(Parameter::Tf)]    = reader.readNonNegative(Parameter::Tf).value_or(1.46);
        p[static_cast<size_t>(Parameter::Vrmin)] = reader.readReal(Parameter::Vrmin).value_or(-ONE<RealT>);
        p[static_cast<size_t>(Parameter::Vrmax)] = reader.readReal(Parameter::Vrmax).value_or(ONE<RealT>);
        p[static_cast<size_t>(Parameter::E1)]    = reader.readReal(Parameter::E1).value_or(2.8);
        p[static_cast<size_t>(Parameter::E2)]    = reader.readReal(Parameter::E2).value_or(3.73);
        p[static_cast<size_t>(Parameter::Se1)]   = reader.readReal(Parameter::Se1).value_or(0.04);
        p[static_cast<size_t>(Parameter::Se2)]   = reader.readReal(Parameter::Se2).value_or(0.33);
        Ispdlim_                                 = reader.readReal(Parameter::Ispdlim).value_or(Ispdlim_);

        if (p[static_cast<size_t>(Ieeet1Parameters::Tr)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(Ieeet1Parameters::Ta)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(Ieeet1Parameters::Te)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(Ieeet1Parameters::Tf)] < TIME_CONSTANT_MINIMUM)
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
      __attribute__((always_inline)) inline void Ieeet1<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
      {
        ScalarT* d = p + Utilities::enum_size<Ieeet1Parameters>();

        const ScalarT minimum{TIME_CONSTANT_MINIMUM};
        p[static_cast<size_t>(Ieeet1Parameters::Tr)] = std::max(p[static_cast<size_t>(Ieeet1Parameters::Tr)], minimum);
        p[static_cast<size_t>(Ieeet1Parameters::Ta)] = std::max(p[static_cast<size_t>(Ieeet1Parameters::Ta)], minimum);
        p[static_cast<size_t>(Ieeet1Parameters::Te)] = std::max(p[static_cast<size_t>(Ieeet1Parameters::Te)], minimum);
        p[static_cast<size_t>(Ieeet1Parameters::Tf)] = std::max(p[static_cast<size_t>(Ieeet1Parameters::Tf)], minimum);

        const ScalarT Ke  = p[static_cast<size_t>(Ieeet1Parameters::Ke)];
        const ScalarT E1  = p[static_cast<size_t>(Ieeet1Parameters::E1)];
        const ScalarT E2  = p[static_cast<size_t>(Ieeet1Parameters::E2)];
        const ScalarT Se1 = p[static_cast<size_t>(Ieeet1Parameters::Se1)];
        const ScalarT Se2 = p[static_cast<size_t>(Ieeet1Parameters::Se2)];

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

        d[static_cast<size_t>(Ieeet1DerivedParameters::SA)] = SA;
        d[static_cast<size_t>(Ieeet1DerivedParameters::SB)] = SB;

        // A zero Ke selects the value derived in initialize()
        if (Ke != ZERO<RealT>)
        {
          d[static_cast<size_t>(Ieeet1DerivedParameters::Ke_eff)] = Ke;
        }
      }

      /**
       * @brief Static method to log time constant warnings
       *
       * @note Guarded by a static std::atomic<bool> flag so the warning is
       *       printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ieeet1: Tr, Ta, Te, and Tf below "
                       << TIME_CONSTANT_MINIMUM
                       << " s are raised to that floor\n";
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ieeet1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = ModelDataT::MonitorableVariables;
        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[7]; });
        monitor_->set(Variable::ksat, [this]
                      {
                        const ScalarT* d = p_.getData() + Utilities::enum_size<Ieeet1Parameters>();
                        return d[static_cast<size_t>(Ieeet1DerivedParameters::SB)]
                               * Math::qramp(y_.getData()[2] - d[static_cast<size_t>(Ieeet1DerivedParameters::SA)]); });
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
