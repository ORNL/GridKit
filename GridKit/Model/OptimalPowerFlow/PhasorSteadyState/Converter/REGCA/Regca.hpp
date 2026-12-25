/**
 * @file Regca.hpp
 * @brief Steady state of Regca.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Converter/REGCA/RegcaData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class RegcaInternalVariables : size_t
      {
        IR,  ///< Real current on the system base
        II,  ///< Imaginary current on the system base
        PBR, ///< Active power into the bus
        QBR, ///< Reactive power into the bus
      };

      enum class RegcaExternalVariables : size_t
      {
        VR, ///< Real bus voltage
        VI, ///< Imaginary bus voltage
        IPCMD,
        IQCMD,
      };

      enum class RegcaInternalConstraints : size_t
      {
        ACTIVE_POWER,
        REACTIVE_POWER,
        ACTIVE_CURRENT,
        HVRCM,
        VOLTAGE,
        LVPL,
      };

      enum class RegcaExternalConstraints : size_t
      {
        DP, ///< Active power into the bus
        DQ, ///< Reactive power into the bus
      };

      /// Steady state of the PhasorDynamics `Regca`
      template <typename scalar_type, typename index_type>
      class Regca final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = RegcaData<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = RegcaInternalVariables;
        using ExternalVariablesT   = RegcaExternalVariables;
        using InternalConstraintsT = RegcaInternalConstraints;
        using ExternalConstraintsT = RegcaExternalConstraints;
        using BusesT               = RegcaBuses;
        using SignalInputsT        = RegcaSignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<RegcaSignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::IR, InternalVariablesT::II, InternalVariablesT::PBR, InternalVariablesT::QBR};

        explicit Regca(const ModelDataT& data);

        Model::ConfigurationChecks verify() const override;
        int                        tagInequality() override;
        int                        initialize() override;
        int                        evaluateGradient() override;
        int                        evaluateJacobian() override;
        int                        evaluateHessian(RealT sigma) override;

        [[gnu::always_inline]] ScalarT objective(const ScalarT* x, const ScalarT* external) const override;
        [[gnu::always_inline]] void    internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;
        [[gnu::always_inline]] void    externalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(RegcaSignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(RegcaSignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

        const ScalarT& P() const
        {
          return this->externalConstraint(static_cast<IdxT>(RegcaExternalConstraints::DP));
        }

        const ScalarT& Q() const
        {
          return this->externalConstraint(static_cast<IdxT>(RegcaExternalConstraints::DQ));
        }

      private:
        bool                   sL_{false};
        RealT                  IL1_{0};
        RealT                  VL0_{0};
        RealT                  VL1_{0};
        RealT                  VA0_{0};
        RealT                  VA1_{0};
        RealT                  Vhvmax_{0};
        bool                   in_service_{true};
        RealT                  u_{ONE<RealT>};
        static constexpr RealT KL_{100.0};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
