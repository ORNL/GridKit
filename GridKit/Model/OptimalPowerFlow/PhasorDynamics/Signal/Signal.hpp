/**
 * @file Signal.hpp
 * @brief Declaration of a signal of the steady state of a PhasorDynamics case.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorDynamics/Signal/SignalData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorDynamics
    {
      /// Internal variables of a `Signal`
      enum class SignalInternalVariables : size_t
      {
        VALUE, ///< \f$s\f$ Value of the signal [p.u.]
      };

      /// Internal constraints of a `Signal`
      enum class SignalInternalConstraints : size_t
      {
        BALANCE, ///< Contributions of the connected models minus the value [p.u.]
      };

      /// PhasorDynamics signal, the sum of what the connected models add to it
      template <typename scalar_type, typename index_type>
      class Signal final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = SignalData<RealT, IdxT>;

      public:
        using InternalVariablesT   = SignalInternalVariables;
        using ExternalVariablesT   = Utilities::EmptyEnum;
        using InternalConstraintsT = SignalInternalConstraints;
        using ExternalConstraintsT = Utilities::EmptyEnum;

        static constexpr std::array<IdxT, 0> NUM_PORT_VARIABLES{};
        static constexpr std::array<IdxT, 0> NUM_PORT_CONSTRAINTS{};

        /// A port to the signal reads its value or contributes to its balance
        static constexpr IdxT NUM_SHARED_VARIABLES   = Utilities::enum_size<SignalInternalVariables>();
        static constexpr IdxT NUM_SHARED_CONSTRAINTS = Utilities::enum_size<SignalInternalConstraints>();

        explicit Signal(const ModelDataT& data);

        const ScalarT& value() const
        {
          return this->x().getData()[static_cast<IdxT>(SignalInternalVariables::VALUE)];
        }

        Model::ConfigurationChecks verify() const override;

        int evaluateJacobian() override;

        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;
      };
    } // namespace PhasorDynamics
  } // namespace OptimalPowerFlow
} // namespace GridKit
