/**
 * @file Ieeet1.hpp
 * @brief Steady state of Ieeet1.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/IEEET1/Ieeet1Data.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class Ieeet1InternalVariables : size_t
      {
        EFD, ///< Field voltage
      };

      enum class Ieeet1ExternalVariables : size_t
      {
        VR,    ///< Real bus voltage
        VI,    ///< Imaginary bus voltage
        OMEGA, ///< Speed deviation
        VREF,
        VS,
        VUEL,
        VOEL,
      };

      enum class Ieeet1InternalConstraints : size_t
      {
        REFERENCE,
        REGULATOR,
      };

      enum class Ieeet1ExternalConstraints : size_t
      {
        DP, ///< Active power into the bus
        DQ, ///< Reactive power into the bus
      };

      /// Steady state of the PhasorDynamics `Ieeet1`
      template <typename scalar_type, typename index_type>
      class Ieeet1 final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = Ieeet1Data<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = Ieeet1InternalVariables;
        using ExternalVariablesT   = Ieeet1ExternalVariables;
        using InternalConstraintsT = Ieeet1InternalConstraints;
        using ExternalConstraintsT = Ieeet1ExternalConstraints;
        using BusesT               = Ieeet1Buses;
        using SignalInputsT        = Ieeet1SignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<Ieeet1SignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::EFD};

        explicit Ieeet1(const ModelDataT& data);

        Model::ConfigurationChecks  verify() const override;
        int                         tagInequality() override;
        int                         initialize() override;
        int                         evaluateJacobian() override;
        int                         evaluateHessian(RealT sigma) override;
        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(Ieeet1SignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(Ieeet1SignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

      private:
        RealT uel_on_{};
        RealT oel_on_{};
        RealT Ka_{50.0};
        RealT Ke_{-0.06};
        RealT Vrmin_{-1.0};
        RealT Vrmax_{1.0};
        RealT E1_{2.8};
        RealT E2_{3.73};
        RealT Se1_{0.04};
        RealT Se2_{0.33};
        RealT Ispdlim_{0.0};
        RealT SA_{0};
        RealT SB_{0};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
