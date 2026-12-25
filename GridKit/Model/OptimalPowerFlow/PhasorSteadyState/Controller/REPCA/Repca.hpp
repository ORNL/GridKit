/**
 * @file Repca.hpp
 * @brief Steady state of Repca.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Controller/REPCA/RepcaData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class RepcaInternalVariables : size_t
      {
        QEXT,
        PEXT,
      };

      enum class RepcaExternalVariables : size_t
      {
        VR, ///< Real bus voltage
        VI, ///< Imaginary bus voltage
        IR, ///< Real current on the system base
        II, ///< Imaginary current on the system base
        P,  ///< Active power on the system base
        Q,  ///< Reactive power on the system base
        FREQ,
        VREF,
        PREF,
        QREF,
        FREQREF,
      };

      enum class RepcaInternalConstraints : size_t
      {
        VOLTAGE_REFERENCE,
        ACTIVE_REFERENCE,
        REACTIVE_REFERENCE,
        FREQUENCY_REFERENCE,
        ACTIVE_POWER,
      };

      enum class RepcaExternalConstraints : size_t
      {
        DP, ///< Active power into the bus
        DQ, ///< Reactive power into the bus
      };

      /// Steady state of the PhasorDynamics `Repca`
      template <typename scalar_type, typename index_type>
      class Repca final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = RepcaData<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = RepcaInternalVariables;
        using ExternalVariablesT   = RepcaExternalVariables;
        using InternalConstraintsT = RepcaInternalConstraints;
        using ExternalConstraintsT = RepcaExternalConstraints;
        using BusesT               = RepcaBuses;
        using SignalInputsT        = RepcaSignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<RepcaSignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::QEXT, InternalVariablesT::PEXT};

        explicit Repca(const ModelDataT& data);

        Model::ConfigurationChecks  verify() const override;
        int                         tagInequality() override;
        int                         initialize() override;
        int                         evaluateJacobian() override;
        int                         evaluateHessian(RealT sigma) override;
        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(RepcaSignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(RepcaSignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

      private:
        bool  VcompFlag_{true};
        bool  RefFlag_{true};
        bool  Freqflag_{false};
        RealT Rc_{ZERO<RealT>};
        RealT Xc_{ZERO<RealT>};
        RealT Kc_{ONE<RealT>};
        RealT dbdlow_{ZERO<RealT>};
        RealT dbdupper_{ZERO<RealT>};
        RealT emax_{ONE<RealT>};
        RealT emin_{-ONE<RealT>};
        RealT Qmax_{ONE<RealT>};
        RealT Qmin_{-ONE<RealT>};
        RealT fdbd1_{ZERO<RealT>};
        RealT fdbd2_{ZERO<RealT>};
        RealT femax_{ONE<RealT>};
        RealT femin_{-ONE<RealT>};
        RealT Pmax_{2.0};
        RealT Pmin_{ZERO<RealT>};
        RealT erq_{0};
        RealT ep_{0};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
