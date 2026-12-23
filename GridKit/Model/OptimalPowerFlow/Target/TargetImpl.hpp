/**
 * @file TargetImpl.hpp
 * @brief Definition of an optimal power flow target.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Target/Target.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type, typename quantity_type>
    Target<scalar_type, index_type, quantity_type>::Target(const ModelDataT& data)
      : ComponentT(std::type_identity<Target>{}, data.id),
        value_(data.value)
    {
    }

    template <typename scalar_type, typename index_type, typename quantity_type>
    Model::ConfigurationChecks Target<scalar_type, index_type, quantity_type>::verify() const
    {
      Model::ConfigurationChecks checks("Target");
      checks.check(std::isfinite(value_), "the value must be finite");
      return checks;
    }

    template <typename scalar_type, typename index_type, typename quantity_type>
    [[gnu::always_inline]] typename Target<scalar_type, index_type, quantity_type>::ScalarT
    Target<scalar_type, index_type, quantity_type>::objective([[maybe_unused]] const ScalarT* x,
                                                              const ScalarT*                  external) const
    {
      const ScalarT error = QuantityT::evaluate(external) - value_;
      return HALF<RealT> * error * error;
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
