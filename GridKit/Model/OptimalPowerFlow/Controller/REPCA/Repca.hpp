/**
 * @file Repca.hpp
 * @brief Declaration of an optimal power flow REPCA plant control.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/RepcaData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Controller
    {
      /// Internal variables of a `Repca`
      enum class RepcaInternalVariables : size_t
      {
        VREF, ///< \f$V^\mathrm{ref}\f$ Voltage-control reference [p.u.]
        QREF, ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on the component base [p.u.]
        PREF, ///< \f$P_\mathrm{plant}^\mathrm{ref}\f$ Plant active-power reference on the component base [p.u.]
      };

      /// External variables of a `Repca`, the voltage of its bus, then the signals of its converter and electrical control
      enum class RepcaExternalVariables : size_t
      {
        VR,   ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
        VI,   ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
        IR,   ///< \f$I_\mathrm{r}\f$ Branch real current on the system base [p.u.]
        II,   ///< \f$I_\mathrm{i}\f$ Branch imaginary current on the system base [p.u.]
        P,    ///< \f$P\f$ Branch active power on the system base [p.u.]
        Q,    ///< \f$Q\f$ Branch reactive power on the system base [p.u.]
        QEXT, ///< \f$Q^\mathrm{ext}\f$ Reactive-power command on the system base [p.u.]
      };

      /// Internal constraints of a `Repca`, its steady-state equations first
      enum class RepcaInternalConstraints : size_t
      {
        VOLTAGE,        ///< Voltage reference that the compensated voltage requires [p.u.]
        REACTIVE_POWER, ///< Reactive-power reference that the branch reactive power requires [p.u.]
        ACTIVE_POWER,   ///< Active-power reference that the branch active power requires [p.u.]
        REACTIVE_LIMIT, ///< Reactive-power command, which the plant control limits [p.u.]
      };

      /**
       * @brief REPCA plant control at steady state: the references that the
       * branch power and regulated voltage require
       */
      template <typename scalar_type, typename index_type>
      class Repca final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = PhasorDynamics::Controller::RepcaData<RealT, IdxT>;
        using BusT       = Bus<scalar_type, index_type>;

        using ComponentT::g_lower_;
        using ComponentT::g_upper_;
        using ComponentT::tag_;
        using ComponentT::x_;
        using ComponentT::x_lower_;
        using ComponentT::x_upper_;

      public:
        using InternalVariablesT   = RepcaInternalVariables;
        using ExternalVariablesT   = RepcaExternalVariables;
        using InternalConstraintsT = RepcaInternalConstraints;
        using ExternalConstraintsT = Utilities::EmptyEnum;

        /// PhasorDynamics ports it connects, in port order
        static constexpr std::tuple PORTS{PhasorDynamics::Controller::RepcaBuses::bus,
                                          PhasorDynamics::Controller::RepcaSignalInputs::ir,
                                          PhasorDynamics::Controller::RepcaSignalInputs::ii,
                                          PhasorDynamics::Controller::RepcaSignalInputs::p,
                                          PhasorDynamics::Controller::RepcaSignalInputs::q,
                                          PhasorDynamics::Controller::RepcaSignalOutputs::qext};

        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{BusT::NUM_SHARED_VARIABLES,
                                                                                                 NUM_SIGNAL_VARIABLES<IdxT>,
                                                                                                 NUM_SIGNAL_VARIABLES<IdxT>,
                                                                                                 NUM_SIGNAL_VARIABLES<IdxT>,
                                                                                                 NUM_SIGNAL_VARIABLES<IdxT>,
                                                                                                 NUM_SIGNAL_VARIABLES<IdxT>};
        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{0, 0, 0, 0, 0, 0};

        explicit Repca(const ModelDataT& data);

        Model::ConfigurationChecks verify() const override;
        int                        tagInequality() override;
        int                        initialize() override;

        int evaluateGradient() override;
        int evaluateJacobian() override;
        int evaluateHessian(RealT sigma) override;

        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        /// Voltage-control reference [p.u.]
        const ScalarT& Vref() const
        {
          return x_.getData()[static_cast<size_t>(RepcaInternalVariables::VREF)];
        }

        /// Reactive-power reference on the component base [p.u.]
        const ScalarT& Qref() const
        {
          return x_.getData()[static_cast<size_t>(RepcaInternalVariables::QREF)];
        }

        /// Plant active-power reference on the component base [p.u.]
        const ScalarT& Pref() const
        {
          return x_.getData()[static_cast<size_t>(RepcaInternalVariables::PREF)];
        }

      private:
        void initializeParameters(const ModelDataT& data);
        void setDerivedParameters();

        RealT mva_{100.0};
        bool  VcompFlag_{true};
        bool  RefFlag_{true};
        RealT Rc_{ZERO<RealT>};
        RealT Xc_{ZERO<RealT>};
        RealT Kc_{ONE<RealT>};
        RealT dbdlow_{ZERO<RealT>};
        RealT dbdupper_{ZERO<RealT>};
        RealT Qmax_{ONE<RealT>};
        RealT Qmin_{-ONE<RealT>};
        RealT Pmax_{2.0};
        RealT Pmin_{ZERO<RealT>};

        RealT vcomp_on_{ONE<RealT>};   ///< Line-drop compensation as a factor
        RealT vcomp_off_{ZERO<RealT>}; ///< Reactive droop as a factor
        RealT ref_on_{ONE<RealT>};     ///< Voltage control as a factor
        RealT ref_off_{ZERO<RealT>};   ///< Reactive-power control as a factor
        RealT deadband_{ZERO<RealT>};  ///< Reactive-loop error at the middle of its deadband [p.u.]
      };
    } // namespace Controller
  } // namespace OptimalPowerFlow
} // namespace GridKit
