/**
 * @file Hygov.hpp
 * @brief Steady state of Hygov.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Governor/HYGOV/HygovData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class HygovInternalVariables : size_t
      {
        PM,   ///< Mechanical power on the system base
        GATE, ///< Gate position
      };

      enum class HygovExternalVariables : size_t
      {
        OMEGA, ///< Speed deviation
        PREF,
        PAUX,
      };

      enum class HygovInternalConstraints : size_t
      {
        MECHANICAL,
        REFERENCE,
      };

      /// Steady state of the PhasorDynamics `Hygov`
      template <typename scalar_type, typename index_type>
      class Hygov final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = HygovData<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = HygovInternalVariables;
        using ExternalVariablesT   = HygovExternalVariables;
        using InternalConstraintsT = HygovInternalConstraints;
        using ExternalConstraintsT = Utilities::EmptyEnum;
        using BusesT               = HygovBuses;
        using SignalInputsT        = HygovSignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<HygovSignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::PM};

        explicit Hygov(const ModelDataT& data);

        Model::ConfigurationChecks  verify() const override;
        int                         initialize() override;
        int                         evaluateJacobian() override;
        int                         evaluateHessian(RealT sigma) override;
        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(HygovSignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(HygovSignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

      private:
        RealT                Rperm_{0.04};
        RealT                Gmin_{ZERO<RealT>};
        RealT                Gmax_{ONE<RealT>};
        RealT                At_{1.2};
        RealT                Qnl_{0.05};
        RealT                Hdam_{ONE<RealT>};
        std::array<RealT, 6> Gv_{};
        std::array<RealT, 6> Pgv_{};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
