/**
 * @file Esdc1a.hpp
 * @brief Steady state of Esdc1a.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/ESDC1A/Esdc1aData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class Esdc1aInternalVariables : size_t
      {
        EFD, ///< Field voltage
        EV,  ///< Voltage error before the high-value gate
      };

      enum class Esdc1aExternalVariables : size_t
      {
        VR,    ///< Real bus voltage
        VI,    ///< Imaginary bus voltage
        OMEGA, ///< Speed deviation
        VREF,
        VS,
        VUEL,
      };

      enum class Esdc1aInternalConstraints : size_t
      {
        REFERENCE,
        REGULATOR,
        GATE,
      };

      enum class Esdc1aExternalConstraints : size_t
      {
        DP, ///< Active power into the bus
        DQ, ///< Reactive power into the bus
      };

      /// Steady state of the PhasorDynamics `Esdc1a`
      template <typename scalar_type, typename index_type>
      class Esdc1a final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = Esdc1aData<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = Esdc1aInternalVariables;
        using ExternalVariablesT   = Esdc1aExternalVariables;
        using InternalConstraintsT = Esdc1aInternalConstraints;
        using ExternalConstraintsT = Esdc1aExternalConstraints;
        using BusesT               = Esdc1aBuses;
        using SignalInputsT        = Esdc1aSignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<Esdc1aSignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::EFD};

        explicit Esdc1a(const ModelDataT& data);

        Model::ConfigurationChecks  verify() const override;
        int                         tagInequality() override;
        int                         initialize() override;
        int                         evaluateJacobian() override;
        int                         evaluateHessian(RealT sigma) override;
        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(Esdc1aSignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(Esdc1aSignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

      private:
        RealT Ka_{40.0};
        RealT Ke_{0.1};
        RealT Vrmin_{-1.0};
        RealT Vrmax_{ONE<RealT>};
        RealT E1_{2.8};
        RealT E2_{3.7};
        RealT Se1_{0.08};
        RealT Se2_{0.33};
        bool  Spdmlt_{false};
        IdxT  UEL_{0};
        bool  exclim_{true};
        RealT SA_{0};
        RealT SB_{0};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
