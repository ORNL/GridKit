/**
 * @file Scrx.hpp
 * @brief Steady state of Scrx.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/SCRX/ScrxData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class ScrxInternalVariables : size_t
      {
        EFD,  ///< Field voltage
        EFDP, ///< Field voltage before the source multiplier
        DRIVE,
      };

      enum class ScrxExternalVariables : size_t
      {
        VR, ///< Real bus voltage
        VI, ///< Imaginary bus voltage
        EC,
        ET,
        VREF,
        VUEL,
        VS,
        VOEL,
      };

      enum class ScrxInternalConstraints : size_t
      {
        FIELD,
        REGULATOR,
        REFERENCE,
        COMPENSATED,
        TERMINAL,
      };

      enum class ScrxExternalConstraints : size_t
      {
        DP, ///< Active power into the bus
        DQ, ///< Reactive power into the bus
      };

      /// Steady state of the PhasorDynamics `Scrx`
      template <typename scalar_type, typename index_type>
      class Scrx final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = ScrxData<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = ScrxInternalVariables;
        using ExternalVariablesT   = ScrxExternalVariables;
        using InternalConstraintsT = ScrxInternalConstraints;
        using ExternalConstraintsT = ScrxExternalConstraints;
        using BusesT               = ScrxBuses;
        using SignalInputsT        = ScrxSignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<ScrxSignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::EFD};

        explicit Scrx(const ModelDataT& data);

        Model::ConfigurationChecks  verify() const override;
        int                         tagInequality() override;
        int                         initialize() override;
        int                         evaluateJacobian() override;
        int                         evaluateHessian(RealT sigma) override;
        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(ScrxSignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(ScrxSignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

      private:
        RealT K_{1};
        RealT Te_{0};
        RealT Efdmin_{-5};
        RealT Efdmax_{5};
        RealT Cswitch_{0};
        RealT uel_on_{};
        RealT oel_on_{};
        bool  ec_connected_{false};
        bool  et_connected_{false};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
