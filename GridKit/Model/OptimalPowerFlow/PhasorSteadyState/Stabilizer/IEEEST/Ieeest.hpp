/**
 * @file Ieeest.hpp
 * @brief Steady state of Ieeest.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Stabilizer/IEEEST/IeeestData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class IeeestInternalVariables : size_t
      {
        OUTPUT,
      };

      enum class IeeestExternalVariables : size_t
      {
        INPUT,
      };

      enum class IeeestInternalConstraints : size_t
      {
        STABILIZER,
      };

      /// Steady state of the PhasorDynamics `Ieeest`
      template <typename scalar_type, typename index_type>
      class Ieeest final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = IeeestData<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = IeeestInternalVariables;
        using ExternalVariablesT   = IeeestExternalVariables;
        using InternalConstraintsT = IeeestInternalConstraints;
        using ExternalConstraintsT = Utilities::EmptyEnum;
        using BusesT               = IeeestBuses;
        using SignalInputsT        = IeeestSignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<IeeestSignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::OUTPUT};

        explicit Ieeest(const ModelDataT& data);

        Model::ConfigurationChecks  verify() const override;
        int                         evaluateJacobian() override;
        int                         evaluateHessian(RealT sigma) override;
        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(IeeestSignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(IeeestSignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

      private:
        RealT T6_{1};
        RealT Ks_{1};
        RealT Lsmin_{-0.1};
        RealT Lsmax_{0.1};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
