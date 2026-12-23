/**
 * @file Target.hpp
 * @brief Declaration of an optimal power flow target.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/Quantity.hpp>
#include <GridKit/Model/OptimalPowerFlow/Target/TargetData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /**
     * @brief Objective that brings a quantity close to a value
     *
     * @tparam quantity_type - Quantity of the variables at the ports. @see Quantity.hpp
     */
    template <typename scalar_type, typename index_type, typename quantity_type>
    class Target final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using ModelDataT = TargetData<RealT>;
      using QuantityT  = quantity_type;

    public:
      using InternalVariablesT   = Utilities::EmptyEnum;
      using ExternalVariablesT   = typename QuantityT::VariablesT;
      using InternalConstraintsT = Utilities::EmptyEnum;
      using ExternalConstraintsT = Utilities::EmptyEnum;

      static constexpr auto NUM_PORT_VARIABLES = QuantityT::NUM_PORT_VARIABLES;

      static constexpr std::array<IdxT, NUM_PORT_VARIABLES.size()> NUM_PORT_CONSTRAINTS{};

      explicit Target(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;

      int evaluateGradient() override;
      int evaluateHessian(RealT sigma) override;

      [[gnu::always_inline]] ScalarT objective(const ScalarT* x, const ScalarT* external) const override;

    private:
      RealT value_{ZERO<RealT>};
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
