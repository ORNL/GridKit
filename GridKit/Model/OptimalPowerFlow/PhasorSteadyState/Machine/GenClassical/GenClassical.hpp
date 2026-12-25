/**
 * @file GenClassical.hpp
 * @brief Steady state of GenClassical.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GenClassical/GenClassicalData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class GenClassicalInternalVariables : size_t
      {
        OMEGA, ///< Speed deviation
        P,     ///< Active power on the system base
        Q,     ///< Reactive power on the system base
      };

      enum class GenClassicalExternalVariables : size_t
      {
        VR,  ///< Real bus voltage
        VI,  ///< Imaginary bus voltage
        PM,  ///< Mechanical power on the system base
        EFD, ///< Field voltage
      };

      enum class GenClassicalInternalConstraints : size_t
      {
        SYNCHRONOUS,
        MECHANICAL,
        FIELD,
      };

      enum class GenClassicalExternalConstraints : size_t
      {
        DP, ///< Active power into the bus
        DQ, ///< Reactive power into the bus
      };

      /// Steady state of the PhasorDynamics `GenClassical`
      template <typename scalar_type, typename index_type>
      class GenClassical final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = GenClassicalData<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = GenClassicalInternalVariables;
        using ExternalVariablesT   = GenClassicalExternalVariables;
        using InternalConstraintsT = GenClassicalInternalConstraints;
        using ExternalConstraintsT = GenClassicalExternalConstraints;
        using BusesT               = GenClassicalBuses;
        using SignalInputsT        = GenClassicalSignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<GenClassicalSignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::OMEGA};

        explicit GenClassical(const ModelDataT& data);

        Model::ConfigurationChecks verify() const override;
        int                        initialize() override;
        int                        evaluateGradient() override;
        int                        evaluateJacobian() override;
        int                        evaluateHessian(RealT sigma) override;

        [[gnu::always_inline]] ScalarT objective(const ScalarT* x, const ScalarT* external) const override;
        [[gnu::always_inline]] void    internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;
        [[gnu::always_inline]] void    externalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(GenClassicalSignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(GenClassicalSignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

        const ScalarT& P() const
        {
          return this->externalConstraint(static_cast<IdxT>(GenClassicalExternalConstraints::DP));
        }

        const ScalarT& Q() const
        {
          return this->externalConstraint(static_cast<IdxT>(GenClassicalExternalConstraints::DQ));
        }

      private:
        RealT Ra_{0.0};
        RealT Xdp_{0.2};
        bool  in_service_{true};
        RealT u_{ONE<RealT>};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
