/**
 * @file Reecb.hpp
 * @brief Declaration of an optimal power flow REECB electrical control.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECB/ReecbData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Controller
    {
      /// Internal variables of a `Reecb`
      enum class ReecbInternalVariables : size_t
      {
        VT,     ///< \f$V_T\f$ Terminal voltage magnitude [p.u.]
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active-power reference on the component base [p.u.]
        QEXT,   ///< \f$Q^\mathrm{ext}\f$ Volt/VAr reference on the system base, a voltage in direct-voltage mode [p.u.]
        PFAREF, ///< \f$\phi^\mathrm{ref}\f$ Power-factor angle reference [rad]
      };

      /// External variables of a `Reecb`, the voltage of its bus, then the signals of its converter
      enum class ReecbExternalVariables : size_t
      {
        VR,    ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
        VI,    ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command on the system base [p.u.]
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command on the system base [p.u.]
        PE,    ///< \f$P_\mathrm{e}\f$ Active-power feedback on the system base [p.u.]
        QGEN,  ///< \f$Q^\mathrm{gen}\f$ Reactive-power feedback on the system base [p.u.]
      };

      /// Internal constraints of a `Reecb`, its steady-state equations first
      enum class ReecbInternalConstraints : size_t
      {
        VOLTAGE,        ///< Terminal voltage magnitude of the bus voltage [p.u.]
        ACTIVE_POWER,   ///< Active-power reference that the active-current command requires [p.u.]
        REACTIVE_POWER, ///< Volt/VAr reference that the reactive-current command requires [p.u.]
        POWER_FACTOR,   ///< Power-factor angle reference that the reactive power requires [rad]
        REACTIVE_LIMIT, ///< Reactive-power feedback, which the reactive-power controller limits [p.u.]
        IM2,            ///< \f$I_p^2 + I_q^2\f$ Squared current command magnitude [p.u.]
      };

      /**
       * @brief REECB electrical control at steady state: the references that
       * the current commands of its converter require
       */
      template <typename scalar_type, typename index_type>
      class Reecb final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = PhasorDynamics::Controller::ReecbData<RealT, IdxT>;
        using BusT       = Bus<scalar_type, index_type>;

        using ComponentT::g_lower_;
        using ComponentT::g_upper_;
        using ComponentT::tag_;
        using ComponentT::x_;
        using ComponentT::x_lower_;
        using ComponentT::x_upper_;

      public:
        using InternalVariablesT   = ReecbInternalVariables;
        using ExternalVariablesT   = ReecbExternalVariables;
        using InternalConstraintsT = ReecbInternalConstraints;
        using ExternalConstraintsT = Utilities::EmptyEnum;

        /// PhasorDynamics ports it connects, in port order
        static constexpr std::tuple PORTS{PhasorDynamics::Controller::ReecbBuses::bus,
                                          PhasorDynamics::Controller::ReecbSignalOutputs::ipcmd,
                                          PhasorDynamics::Controller::ReecbSignalOutputs::iqcmd,
                                          PhasorDynamics::Controller::ReecbSignalInputs::pe,
                                          PhasorDynamics::Controller::ReecbSignalInputs::qgen};

        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{BusT::NUM_SHARED_VARIABLES,
                                                                                                 NUM_SIGNAL_VARIABLES<IdxT>,
                                                                                                 NUM_SIGNAL_VARIABLES<IdxT>,
                                                                                                 NUM_SIGNAL_VARIABLES<IdxT>,
                                                                                                 NUM_SIGNAL_VARIABLES<IdxT>};
        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{0, 0, 0, 0, 0};

        /// PhasorDynamics signals it gives, each with the internal variable that gives it
        static constexpr std::tuple<std::pair<PhasorDynamics::Controller::ReecbSignalInputs, ReecbInternalVariables>> SIGNALS{
            std::pair{PhasorDynamics::Controller::ReecbSignalInputs::qext, ReecbInternalVariables::QEXT}};

        explicit Reecb(const ModelDataT& data);

        Model::ConfigurationChecks verify() const override;
        int                        tagInequality() override;
        int                        initialize() override;

        int evaluateGradient() override;
        int evaluateJacobian() override;
        int evaluateHessian(RealT sigma) override;

        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        /// Active-power reference on the component base [p.u.]
        const ScalarT& Pref() const
        {
          return x_.getData()[static_cast<size_t>(ReecbInternalVariables::PREF)];
        }

        /// Volt/VAr reference on the system base, a voltage in direct-voltage mode [p.u.]
        const ScalarT& Qext() const
        {
          return x_.getData()[static_cast<size_t>(ReecbInternalVariables::QEXT)];
        }

      private:
        void initializeParameters(const ModelDataT& data);
        void setDerivedParameters();

        /// Measured voltage below which the PhasorDynamics model holds its divisor [p.u.]
        static constexpr RealT VMEAS_MINIMUM{0.01};

        RealT mva_{0};
        bool  PfFlag_{false};
        bool  VFlag_{false};
        bool  QFlag_{false};
        RealT Vdip_{0.85};
        RealT Vup_{1.15};
        RealT Qmax_{0.436};
        RealT Qmin_{-0.436};
        RealT Vmax_{1.1};
        RealT Vmin_{0.9};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT Imax_{1.3};

        RealT pf_on_{ZERO<RealT>};    ///< Power-factor control as a factor
        RealT pf_off_{ONE<RealT>};    ///< Reactive-power control as a factor
        RealT q_off_{ONE<RealT>};     ///< Reactive-current lag as a factor
        RealT q_pi_on_{ZERO<RealT>};  ///< Reactive-power controller as a factor
        RealT v_ref_on_{ZERO<RealT>}; ///< Direct-voltage mode as a factor
        RealT q_ref_on_{ONE<RealT>};  ///< Reactive-power reference as a factor
      };
    } // namespace Controller
  } // namespace OptimalPowerFlow
} // namespace GridKit
