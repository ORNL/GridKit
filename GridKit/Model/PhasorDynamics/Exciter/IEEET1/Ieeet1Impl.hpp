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
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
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
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ieeet1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ieeet1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ieeet1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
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
        this->allocateVectors();
        w_.setToZero();

        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<Ieeet1SignalOutputs::efd>())
        {
          port.link(&h[EFD], &h_indices[EFD]);
        }

        return 0;
      }

      /**
       * @brief Verify parameter values and attached signal links
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeet1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeet1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ <= Vrmax_, "Vrmin must be less than or equal to Vrmax");
        checks.check(Ispdlim_ == ZERO<RealT> || Ispdlim_ == ONE<RealT>,
                     "Ispdlim must be 0 or 1");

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
        if (!this->verifyAndLog())
        {
          Log::error() << "Ieeet1: cannot initialize with invalid configuration\n";
          return 1;
        }

        // External Variables
        ScalarT efd0{0};

        auto*       y  = y_.getData();
        auto*       yp = yp_.getData();
        const auto* h  = h_.getData();

        // Initial Efd set by generator
        // The exciter object has no way of knowing if the generator
        // has set the initial value for Efd.
        // TODO: Build protections in system initialization call to
        // ensure Efd is initialized externally before the exciter initializes
        // other variables.
        if (ports_.out.template get<Ieeet1SignalOutputs::efd>())
        {
          efd0 = h[EFD]; ///<- generator needs to be initialized first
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
        const auto& bus   = bus_ports_.template get<ModelDataT::Buses::bus>();
        const auto& vreal = bus->Vr();
        const auto& vimag = bus->Vi();
        ScalarT     Ec    = std::sqrt(vreal * vreal + vimag * vimag);

        ScalarT efdp = efd0 / (ONE<RealT> + omega * Ispdlim_);
        ScalarT ksat = SB_ * Math::qramp(efdp - SA_);
        if (Ke_ == ZERO<RealT>)
        {
          Ke_eff_ = (Vrmax_ / 10.0 - static_cast<RealT>(ksat))
                    / static_cast<RealT>(efdp);
          if (!std::isfinite(Ke_eff_))
          {
            Log::error() << "Ieeet1: derived effective Ke must be finite\n";
            return 1;
          }
          Log::misc() << "Ieeet1: Ke is zero so effective Ke is derived during initialization\n";
        }
        else
        {
          Ke_eff_ = Ke_;
        }

        ScalarT ve  = ksat;
        ScalarT vr  = Ke_eff_ * efdp + ve;
        ScalarT vtr = vr / Ka_;
        ScalarT vf{0};
        ScalarT vfx = (Kf_ / Tf_) * efdp;

        const ScalarT vref = Ec + vtr + vf - vs - uel_on_ * vuel - oel_on_ * voel;

        y[VTS]  = Ec;   // Sensed term volt
        y[VR]   = vr;   // Voltage reg
        y[EFDP] = efdp; // Efd pre mult
        y[VFX]  = vfx;  // Exciter feedback
        y[VTR]  = vtr;  // Term Volt Err
        y[VF]   = vf;   // Feedback volt
        y[VE]   = ve;   // Excit. Cntrl Volt
        y[KSAT] = ksat; // Saturation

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
        tag_[VTS]  = true;  // Sensed term volt
        tag_[VR]   = true;  // Voltage reg
        tag_[EFDP] = true;  // Efd pre mult
        tag_[VFX]  = true;  // Exciter feedback
        tag_[VTR]  = false; // Term Volt Err
        tag_[VF]   = false; // Feedback volt
        tag_[VE]   = false; // Excit. Cntrl Volt
        tag_[KSAT] = false; // Saturation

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
          const ScalarT* w,
          ScalarT*       f)
      {
        // Read bus voltage components
        ScalarT vreal = w[VREAL];
        ScalarT vimag = w[VIMAG];
        ScalarT Ec    = std::sqrt(vreal * vreal + vimag * vimag);

        // Read Internal Variables
        ScalarT vts  = y[VTS];  // Sensed term volt
        ScalarT vr   = y[VR];   // Voltage reg
        ScalarT efdp = y[EFDP]; // Efd pre mult
        ScalarT vfx  = y[VFX];  // Exciter feedback
        ScalarT vtr  = y[VTR];  // Term Volt Err
        ScalarT vf   = y[VF];   // Feedback volt
        ScalarT ve   = y[VE];   // Excit. Cntrl Volt
        ScalarT ksat = y[KSAT]; // Saturation

        // Read Internal Derivatives
        ScalarT vts_dot  = yp[VTS];
        ScalarT vr_dot   = yp[VR];
        ScalarT efdp_dot = yp[EFDP];
        ScalarT vfx_dot  = yp[VFX];

        // Set signal variable aliases
        ScalarT vref = w[VREF];
        ScalarT vs   = w[VS];
        ScalarT vuel = w[VUEL];
        ScalarT voel = w[VOEL];

        // The 'pre-limit' derivative of Vr.
        ScalarT func = (-vr + Ka_ * vtr) / Ta_;

        // Internal Differential Equations
        f[VTS]  = -vts_dot + (Ec - vts) / Tr_;
        f[VR]   = -vr_dot + Math::antiwindup(vr, func, Vrmin_, Vrmax_);
        f[EFDP] = -efdp_dot + (vr - ve - Ke_eff_ * efdp) / Te_;
        f[VFX]  = -vfx_dot + vf / Tf_;

        // Internal Algebraic Equations
        f[VTR]  = -vts + vref + vs + uel_on_ * vuel + oel_on_ * voel - vtr - vf;
        f[VF]   = -Tf_ * (vf + vfx) + Kf_ * efdp;
        f[VE]   = -ve + ksat;
        f[KSAT] = -ksat + SB_ * Math::qramp(efdp - SA_);

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieeet1<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT* w,
          ScalarT*       h)
      {
        h[EFD] = (ONE<RealT> + Ispdlim_ * w[OMEGA]) * y[EFDP];

        return 0;
      }

      /**
       * @brief Map external variables and coupling terms to system indices
       *
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::setIndices()
      {
        w_indices_.setToConst(INVALID_INDEX<IdxT>);

        auto* w_indices = w_indices_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);

        if (auto speed_port = ports_.in.template get<Ieeet1SignalInputs::speed>())
        {
          w_indices[OMEGA] = speed_port.signalVariableIndex();
        }
        if (auto vref_port = ports_.in.template get<Ieeet1SignalInputs::vref>())
        {
          w_indices[VREF] = vref_port.signalVariableIndex();
        }
        if (auto vs_port = ports_.in.template get<Ieeet1SignalInputs::vs>())
        {
          w_indices[VS] = vs_port.signalVariableIndex();
        }
        if (auto vuel_port = ports_.in.template get<Ieeet1SignalInputs::vuel>())
        {
          w_indices[VUEL] = vuel_port.signalVariableIndex();
        }
        if (auto voel_port = ports_.in.template get<Ieeet1SignalInputs::voel>())
        {
          w_indices[VOEL] = voel_port.signalVariableIndex();
        }

        w_indices_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::gather()
      {
        auto* w = w_.getData();

        // Attached signals are read live; unattached ones keep the latched value.
        w[OMEGA] = omega_set_;
        w[VREF]  = vref_set_;
        w[VS]    = vs_set_;
        w[VUEL]  = vuel_set_;
        w[VOEL]  = voel_set_;

        if (auto speed_port = ports_.in.template get<Ieeet1SignalInputs::speed>())
        {
          w[OMEGA] = speed_port.readSignal();
        }
        if (auto vref_port = ports_.in.template get<Ieeet1SignalInputs::vref>())
        {
          w[VREF] = vref_port.readSignal();
        }
        if (auto vs_port = ports_.in.template get<Ieeet1SignalInputs::vs>())
        {
          w[VS] = vs_port.readSignal();
        }
        if (auto vuel_port = ports_.in.template get<Ieeet1SignalInputs::vuel>())
        {
          w[VUEL] = vuel_port.readSignal();
        }
        if (auto voel_port = ports_.in.template get<Ieeet1SignalInputs::voel>())
        {
          w[VOEL] = voel_port.readSignal();
        }

        // Bus voltages
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

        w[VREAL] = bus->Vr();
        w[VIMAG] = bus->Vi();

        w_.setDataUpdated();
      }

      /**
       * @brief Residual evaluation
       *
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::evaluateResidual()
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
       * @brief Initialization Exciter Parameters from data structure
       */
      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Parameter = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ieeet1");

        Tr_      = reader.readNonNegative(Parameter::Tr).value_or(Tr_);
        Ka_      = reader.readReal(Parameter::Ka).value_or(Ka_);
        Ta_      = reader.readNonNegative(Parameter::Ta).value_or(Ta_);
        Ke_      = reader.readReal(Parameter::Ke).value_or(Ke_);
        Te_      = reader.readNonNegative(Parameter::Te).value_or(Te_);
        Kf_      = reader.readReal(Parameter::Kf).value_or(Kf_);
        Tf_      = reader.readNonNegative(Parameter::Tf).value_or(Tf_);
        Vrmin_   = reader.readReal(Parameter::Vrmin).value_or(Vrmin_);
        Vrmax_   = reader.readReal(Parameter::Vrmax).value_or(Vrmax_);
        E1_      = reader.readReal(Parameter::E1).value_or(E1_);
        E2_      = reader.readReal(Parameter::E2).value_or(E2_);
        Se1_     = reader.readReal(Parameter::Se1).value_or(Se1_);
        Se2_     = reader.readReal(Parameter::Se2).value_or(Se2_);
        Ispdlim_ = reader.readReal(Parameter::Ispdlim).value_or(Ispdlim_);

        setDerivedParameters();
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

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM
            || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);

        SA_ = ZERO<RealT>;
        SB_ = ZERO<RealT>;

        const bool saturation_disabled =
            Se1_ == ZERO<RealT> && Se2_ == ZERO<RealT>;

        if (saturation_disabled)
        {
          return;
        }

        const bool sat_ordered = (E2_ > E1_ && Se2_ > Se1_) || (E2_ < E1_ && Se2_ < Se1_);
        if (E1_ <= ZERO<RealT> || E2_ <= ZERO<RealT>
            || Se1_ < ZERO<RealT> || Se2_ < ZERO<RealT>
            || !sat_ordered)
        {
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

        // Solution 1 (Aligned with PW)
        SA_ = (C * E1_ - E2_) / (C - ONE<RealT>);
        SB_ = Se1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ieeet1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::initializeMonitor()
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
            Variable::ksat,
            [this]
            {
              const auto* y = y_.getData();
              return SB_ * Math::qramp(y[EFDP] - SA_);
            });
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
