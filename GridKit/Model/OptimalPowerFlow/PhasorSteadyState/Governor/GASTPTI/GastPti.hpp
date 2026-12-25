/**
 * @file GastPti.hpp
 * @brief Steady state of GastPti.
 */

#pragma once

#include <array>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Governor/GASTPTI/GastPtiData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      enum class GastPtiInternalVariables : size_t
      {
        PM, ///< Mechanical power on the system base
      };

      enum class GastPtiExternalVariables : size_t
      {
        OMEGA, ///< Speed deviation
        PREF,
      };

      enum class GastPtiInternalConstraints : size_t
      {
        SELECTOR,
        FLOW,
      };

      /// Steady state of the PhasorDynamics `GastPti`
      template <typename scalar_type, typename index_type>
      class GastPti final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = GastPtiData<RealT, IdxT>;
        using SignalT    = Model::Signal<IdxT>;

      public:
        using InternalVariablesT   = GastPtiInternalVariables;
        using ExternalVariablesT   = GastPtiExternalVariables;
        using InternalConstraintsT = GastPtiInternalConstraints;
        using ExternalConstraintsT = Utilities::EmptyEnum;
        using BusesT               = GastPtiBuses;
        using SignalInputsT        = GastPtiSignalInputs;

        static constexpr std::array<InternalVariablesT, Utilities::enum_size<GastPtiSignalOutputs>()> SIGNAL_OUTPUTS{
            InternalVariablesT::PM};

        explicit GastPti(const ModelDataT& data);

        Model::ConfigurationChecks  verify() const override;
        int                         tagInequality() override;
        int                         initialize() override;
        int                         evaluateJacobian() override;
        int                         evaluateHessian(RealT sigma) override;
        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT signal(GastPtiSignalInputs input) const
        {
          return this->inputSignal(static_cast<IdxT>(input));
        }

        SignalT signal(GastPtiSignalOutputs output) const
        {
          return this->internalSignal(static_cast<IdxT>(SIGNAL_OUTPUTS[static_cast<size_t>(output)]));
        }

      private:
        RealT R_{0.05};
        RealT At_{ONE<RealT>};
        RealT Kt_{2.0};
        RealT Vmin_{ZERO<RealT>};
        RealT Vmax_{ONE<RealT>};
        RealT Dturb_{ZERO<RealT>};
      };
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
