/**
 * @file Genrou.hpp
 * @brief Declaration of the steady state of a round-rotor machine.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GENROU/GenrouData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      /// Internal variables of a `Genrou`
      enum class GenrouInternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Speed deviation [p.u.]
        P,     ///< \f$P\f$ Active power on the system base [p.u.]
        Q,     ///< \f$Q\f$ Reactive power on the system base [p.u.]
        KSAT,  ///< \f$k_\mathrm{sat}\f$ Saturation [-]
      };

      /// External variables of a `Genrou`, the voltage of its bus and its signal inputs
      enum class GenrouExternalVariables : size_t
      {
        VR,  ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
        VI,  ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
        PM,  ///< \f$P_\mathrm{m}\f$ Mechanical power on the system base [p.u.]
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage [p.u.]
      };

      /// Internal constraints of a `Genrou`
      enum class GenrouInternalConstraints : size_t
      {
        SYNCHRONOUS, ///< Zero speed deviation [p.u.]
        MECHANICAL,  ///< Mechanical power balance [p.u.]
        FIELD,       ///< Field voltage balance [p.u.]
        SATURATION,  ///< Saturation of the sub-transient flux [-]
      };

      /// External constraint contributions of a `Genrou`, the power into its bus
      enum class GenrouExternalConstraints : size_t
      {
        DP, ///< \f$\Delta P^\mathrm{bus}\f$ Active power into the bus [p.u.]
        DQ, ///< \f$\Delta Q^\mathrm{bus}\f$ Reactive power into the bus [p.u.]
      };

      /// Steady state of the PhasorDynamics `Genrou`
      template <typename scalar_type, typename index_type>
      class Genrou final : public Component<scalar_type, index_type>
      {
        using ComponentT   = Component<scalar_type, index_type>;
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename ComponentT::RealT;
        using ModelDataT   = GenrouData<RealT, IdxT>;
        using BusT         = Bus<scalar_type, index_type>;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;

      public:
        using InternalVariablesT   = GenrouInternalVariables;
        using ExternalVariablesT   = GenrouExternalVariables;
        using InternalConstraintsT = GenrouInternalConstraints;
        using ExternalConstraintsT = GenrouExternalConstraints;
        using SignalInputPortsT    = typename ModelDataT::SignalInputs;

        static constexpr std::array<IdxT, Utilities::enum_size<GenrouPorts>()> NUM_PORT_VARIABLES{
            BusT::NUM_SHARED_VARIABLES};
        static constexpr std::array<IdxT, Utilities::enum_size<GenrouPorts>()> NUM_PORT_CONSTRAINTS{
            BusT::NUM_SHARED_CONSTRAINTS};

        explicit Genrou(const ModelDataT& data);

        Model::ConfigurationChecks verify() const override;
        int                        allocate() override;
        int                        initialize() override;

        int evaluateGradient() override;
        int evaluateJacobian() override;
        int evaluateHessian(RealT sigma) override;

        [[gnu::always_inline]] ScalarT objective(
            const ScalarT* x,
            const ScalarT* external) const override;
        [[gnu::always_inline]] void internalConstraints(const ScalarT* x,
                                                        const ScalarT* external,
                                                        ScalarT*       g) const override;
        [[gnu::always_inline]] void externalConstraints(const ScalarT* x,
                                                        const ScalarT* external,
                                                        ScalarT*       g) const override;

        SignalPortsT& getPorts()
        {
          return signal_ports_;
        }

        /**
         * @param[in] input Machine signal input.
         * @pre The system has been allocated.
         * @return System column of the source, or of the open input.
         */
        IdxT signalIndex(GenrouSignalInputs input) const
        {
          return this->inputIndex(static_cast<IdxT>(input));
        }

        /**
         * @param[in] output Machine signal output.
         * @pre The system has been allocated.
         * @return System column of the internal variable exposed by the output.
         */
        IdxT signalIndex(GenrouSignalOutputs output) const
        {
          const auto variable = SIGNAL_OUTPUTS[static_cast<size_t>(output)];
          return this->variableIndex(static_cast<IdxT>(variable));
        }

        /// Active power into the bus after evaluateConstraints() [p.u.]
        const ScalarT& P() const
        {
          return this->externalConstraint(
              static_cast<IdxT>(GenrouExternalConstraints::DP));
        }

        /// Reactive power into the bus after evaluateConstraints() [p.u.]
        const ScalarT& Q() const
        {
          return this->externalConstraint(
              static_cast<IdxT>(GenrouExternalConstraints::DQ));
        }

      private:
        /// Internal variable of each signal output
        static constexpr std::array<InternalVariablesT,
                                    Utilities::enum_size<GenrouSignalOutputs>()>
            SIGNAL_OUTPUTS{InternalVariablesT::OMEGA};

        void initializeParameters(const ModelDataT& data);
        void setDerivedParameters();

        /// Flux of the `S12` saturation factor [p.u.]
        static constexpr RealT S12_FLUX{1.2};

        SignalPortsT signal_ports_;

        RealT Ra_{0.0};
        RealT Xd_{2.1};
        RealT Xdpp_{0.18};
        RealT Xq_{0.5};
        RealT Xqpp_{0.18};
        RealT Xl_{0.15};
        RealT S10_{0.0};
        RealT S12_{0.0};
        bool  in_service_{true};

        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT Xqd_{ZERO<RealT>};
        RealT u_{ONE<RealT>}; ///< Service status as a factor
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
