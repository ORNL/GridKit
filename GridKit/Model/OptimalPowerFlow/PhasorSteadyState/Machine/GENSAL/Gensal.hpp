/**
 * @file Gensal.hpp
 * @brief Steady state of Gensal.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GENSAL/GensalData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class GensalInternalVariables : size_t
      {
        OMEGA, ///< Speed deviation
        P,     ///< Active power on the system base
        Q,     ///< Reactive power on the system base
      };

      enum class GensalExternalVariables : size_t
      {
        VR,  ///< Real bus voltage
        VI,  ///< Imaginary bus voltage
        PM,  ///< Mechanical power on the system base
        EFD, ///< Field voltage
      };

      enum class GensalInternalConstraints : size_t
      {
        SYNCHRONOUS,
        MECHANICAL,
        FIELD,
      };

      enum class GensalExternalConstraints : size_t
      {
        DP, ///< Active power into the bus
        DQ, ///< Reactive power into the bus
      };

      /// Steady state of the PhasorDynamics `Gensal`
      template <typename scalar_type, typename index_type>
      class Gensal final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = GensalData<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = GensalInternalVariables;
        using ExternalVariablesT   = GensalExternalVariables;
        using InternalConstraintsT = GensalInternalConstraints;
        using ExternalConstraintsT = GensalExternalConstraints;
        using BusesT               = GensalBuses;
        using SignalInputsT        = GensalSignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<GensalSignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::OMEGA};

        explicit Gensal(const ModelDataT& data);

        Model::ConfigurationChecks verify() const override;
        int                        initialize() override;
        int                        evaluateGradient() override;
        int                        evaluateJacobian() override;
        int                        evaluateHessian(RealT sigma) override;

        [[gnu::always_inline]] ScalarT objective(const ScalarT* x, const ScalarT* external) const override;
        [[gnu::always_inline]] void    internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;
        [[gnu::always_inline]] void    externalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(GensalSignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(GensalSignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

        const ScalarT& P() const
        {
          return this->externalConstraint(static_cast<IdxT>(GensalExternalConstraints::DP));
        }

        const ScalarT& Q() const
        {
          return this->externalConstraint(static_cast<IdxT>(GensalExternalConstraints::DQ));
        }

      private:
        RealT                  Ra_{0.0};
        RealT                  Xd_{2.1};
        RealT                  Xdp_{0.2};
        RealT                  Xq_{0.5};
        RealT                  S10_{0.0};
        RealT                  S12_{0.0};
        bool                   in_service_{true};
        RealT                  u_{ONE<RealT>};
        static constexpr RealT S12_FLUX{1.2};
        RealT                  SA_{0};
        RealT                  SB_{0};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
