/**
 * @file Limit.hpp
 * @brief Declaration of an optimal power flow limit.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/Limit/LimitData.hpp>
#include <GridKit/Model/OptimalPowerFlow/Quantity.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Internal constraints of a `Limit`
    enum class LimitInternalConstraints : size_t
    {
      H, ///< \f$h\f$ Quantity
    };

    /**
     * @brief Constraint that keeps a quantity between two values
     *
     * @tparam quantity_type - Quantity of the variables at the ports. @see Quantity.hpp
     */
    template <typename scalar_type, typename index_type, typename quantity_type>
    class Limit final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using ModelDataT = LimitData<RealT>;
      using QuantityT  = quantity_type;

      using ComponentT::g_lower_;
      using ComponentT::g_upper_;
      using ComponentT::tag_;

    public:
      using InternalVariablesT   = Utilities::EmptyEnum;
      using ExternalVariablesT   = typename QuantityT::VariablesT;
      using InternalConstraintsT = LimitInternalConstraints;
      using ExternalConstraintsT = Utilities::EmptyEnum;

      static constexpr auto NUM_PORT_VARIABLES = QuantityT::NUM_PORT_VARIABLES;

      static constexpr std::array<IdxT, NUM_PORT_VARIABLES.size()> NUM_PORT_CONSTRAINTS{};

      explicit Limit(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        tagInequality() override;
      int                        initialize() override;

      int evaluateJacobian() override;
      int evaluateHessian(RealT sigma) override;

      [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

    private:
      RealT min_{-UNBOUNDED<RealT>};
      RealT max_{UNBOUNDED<RealT>};
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
