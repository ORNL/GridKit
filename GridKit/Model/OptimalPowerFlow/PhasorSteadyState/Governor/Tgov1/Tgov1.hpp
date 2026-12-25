/**
 * @file Tgov1.hpp
 * @brief Steady state of Tgov1.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Governor/Tgov1/Tgov1Data.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class Tgov1InternalVariables : size_t
      {
        PM, ///< Mechanical power on the system base
      };

      enum class Tgov1ExternalVariables : size_t
      {
        OMEGA, ///< Speed deviation
        PREF,
      };

      enum class Tgov1InternalConstraints : size_t
      {
        REFERENCE,
        VALVE,
      };

      /// Steady state of the PhasorDynamics `Tgov1`
      template <typename scalar_type, typename index_type>
      class Tgov1 final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = Tgov1Data<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = Tgov1InternalVariables;
        using ExternalVariablesT   = Tgov1ExternalVariables;
        using InternalConstraintsT = Tgov1InternalConstraints;
        using ExternalConstraintsT = Utilities::EmptyEnum;
        using BusesT               = Tgov1Buses;
        using SignalInputsT        = Tgov1SignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<Tgov1SignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::PM};

        explicit Tgov1(const ModelDataT& data);

        Model::ConfigurationChecks  verify() const override;
        int                         tagInequality() override;
        int                         initialize() override;
        int                         evaluateJacobian() override;
        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(Tgov1SignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(Tgov1SignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

      private:
        RealT R_{0.05};
        RealT Pvmin_{ZERO<RealT>};
        RealT Pvmax_{ONE<RealT>};
        RealT Dt_{ZERO<RealT>};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
