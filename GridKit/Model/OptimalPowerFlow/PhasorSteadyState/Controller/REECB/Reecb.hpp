/**
 * @file Reecb.hpp
 * @brief Steady state of Reecb.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Controller/REECB/ReecbData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class ReecbInternalVariables : size_t
      {
        IQCMD,
        IPCMD,
        IQCTL, ///< Reactive current control before the limiter
        ILCAP,
        IQV,
        QREF,
      };

      enum class ReecbExternalVariables : size_t
      {
        VR, ///< Real bus voltage
        VI, ///< Imaginary bus voltage
        PE,
        QGEN,
        QEXT,
        PFAREF,
        PREF,
      };

      enum class ReecbInternalConstraints : size_t
      {
        ACTIVE_CURRENT,
        REACTIVE_CURRENT,
        CONTROL,
        UNUSED_REFERENCE,
        ACTIVE_POWER,
        VOLTAGE,
        ACTIVE_FEEDBACK,
        REACTIVE_FEEDBACK,
        CAPACITY,
        SUPPORT,
        REFERENCE,
      };

      enum class ReecbExternalConstraints : size_t
      {
        DP, ///< Active power into the bus
        DQ, ///< Reactive power into the bus
      };

      /// Steady state of the PhasorDynamics `Reecb`
      template <typename scalar_type, typename index_type>
      class Reecb final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = ReecbData<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = ReecbInternalVariables;
        using ExternalVariablesT   = ReecbExternalVariables;
        using InternalConstraintsT = ReecbInternalConstraints;
        using ExternalConstraintsT = ReecbExternalConstraints;
        using BusesT               = ReecbBuses;
        using SignalInputsT        = ReecbSignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<ReecbSignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::IQCMD, InternalVariablesT::IPCMD};

        explicit Reecb(const ModelDataT& data);

        Model::ConfigurationChecks  verify() const override;
        int                         tagInequality() override;
        int                         initialize() override;
        int                         evaluateJacobian() override;
        int                         evaluateHessian(RealT sigma) override;
        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(ReecbSignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(ReecbSignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

      private:
        RealT                  Vref0_{0};
        RealT                  dbd1_{0};
        RealT                  dbd2_{0};
        RealT                  kqv_{5.0};
        RealT                  Iql1_{-1.1};
        RealT                  Iqh1_{1.1};
        RealT                  Qmax_{0.436};
        RealT                  Qmin_{-0.436};
        RealT                  Vmax_{1.1};
        RealT                  Vmin_{0.9};
        RealT                  Pmax_{1};
        RealT                  Pmin_{0};
        RealT                  Imax_{1.3};
        static constexpr RealT VMEAS_MINIMUM{0.01};
        RealT                  pq_on_{};
        RealT                  pq_off_{};
        RealT                  q_on_{};
        RealT                  q_off_{};
        RealT                  vref0_on_{};
        RealT                  v_ref_on_{};
        RealT                  q_pi_on_{};
        RealT                  pf_on_{};
        bool                   pe_connected_{false};
        bool                   qgen_connected_{false};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
