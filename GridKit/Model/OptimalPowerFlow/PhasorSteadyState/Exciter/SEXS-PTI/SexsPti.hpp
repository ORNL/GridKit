/**
 * @file SexsPti.hpp
 * @brief Steady state of SexsPti.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/SEXS-PTI/SexsPtiData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class SexsPtiInternalVariables : size_t
      {
        EFD, ///< Field voltage
      };

      enum class SexsPtiExternalVariables : size_t
      {
        VR, ///< Real bus voltage
        VI, ///< Imaginary bus voltage
        VREF,
        VS,
        VUEL,
        VOEL,
      };

      enum class SexsPtiInternalConstraints : size_t
      {
        REFERENCE,
      };

      enum class SexsPtiExternalConstraints : size_t
      {
        DP, ///< Active power into the bus
        DQ, ///< Reactive power into the bus
      };

      /// Steady state of the PhasorDynamics `SexsPti`
      template <typename scalar_type, typename index_type>
      class SexsPti final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = SexsPtiData<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = SexsPtiInternalVariables;
        using ExternalVariablesT   = SexsPtiExternalVariables;
        using InternalConstraintsT = SexsPtiInternalConstraints;
        using ExternalConstraintsT = SexsPtiExternalConstraints;
        using BusesT               = SexsPtiBuses;
        using SignalInputsT        = SexsPtiSignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<SexsPtiSignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::EFD};

        explicit SexsPti(const ModelDataT& data);

        Model::ConfigurationChecks  verify() const override;
        int                         initialize() override;
        int                         evaluateJacobian() override;
        int                         evaluateHessian(RealT sigma) override;
        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(SexsPtiSignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(SexsPtiSignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

      private:
        RealT uel_on_{};
        RealT oel_on_{};
        RealT K_{0};
        RealT Efdmin_{0};
        RealT Efdmax_{0};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
