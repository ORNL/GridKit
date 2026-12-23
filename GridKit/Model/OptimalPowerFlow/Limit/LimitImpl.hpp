/**
 * @file LimitImpl.hpp
 * @brief Definition of an optimal power flow limit.
 */

#pragma once

#include <type_traits>

#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Limit/Limit.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type, typename quantity_type>
    Limit<scalar_type, index_type, quantity_type>::Limit(const ModelDataT& data)
      : ComponentT(std::type_identity<Limit>{}, data.id),
        min_(data.min),
        max_(data.max)
    {
    }

    template <typename scalar_type, typename index_type, typename quantity_type>
    Model::ConfigurationChecks Limit<scalar_type, index_type, quantity_type>::verify() const
    {
      Model::ConfigurationChecks checks("Limit");
      checks.check(min_ <= max_, "min must not exceed max");
      return checks;
    }

    template <typename scalar_type, typename index_type, typename quantity_type>
    int Limit<scalar_type, index_type, quantity_type>::tagInequality()
    {
      tag_[static_cast<size_t>(LimitInternalConstraints::H)] = true;
      return 0;
    }

    template <typename scalar_type, typename index_type, typename quantity_type>
    int Limit<scalar_type, index_type, quantity_type>::initialize()
    {
      g_lower_.getData()[static_cast<size_t>(LimitInternalConstraints::H)] = min_;
      g_upper_.getData()[static_cast<size_t>(LimitInternalConstraints::H)] = max_;
      return 0;
    }

    template <typename scalar_type, typename index_type, typename quantity_type>
    [[gnu::always_inline]] void
    Limit<scalar_type, index_type, quantity_type>::internalConstraints([[maybe_unused]] const ScalarT* x,
                                                                       const ScalarT*                  external,
                                                                       ScalarT*                        g) const
    {
      g[static_cast<size_t>(LimitInternalConstraints::H)] = QuantityT::evaluate(external);
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
