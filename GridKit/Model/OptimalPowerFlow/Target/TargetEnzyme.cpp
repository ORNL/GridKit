/**
 * @file TargetEnzyme.cpp
 * @brief Optimal power flow target instantiations with Enzyme derivatives.
 */

#include <GridKit/Model/OptimalPowerFlow/ComponentEnzyme.hpp>

#include "TargetImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type, typename quantity_type>
    int Target<scalar_type, index_type, quantity_type>::evaluateGradient()
    {
      return ComponentT::evaluateGradient(*this);
    }

    template <typename scalar_type, typename index_type, typename quantity_type>
    int Target<scalar_type, index_type, quantity_type>::evaluateHessian(RealT sigma)
    {
      return ComponentT::evaluateHessian(*this, sigma);
    }

    // Available template instantiations
    template class Target<double, size_t, VariableValue>;
    template class Target<double, size_t, VoltageMagnitude>;
    template class Target<double, size_t, ActivePower>;
    template class Target<double, size_t, ReactivePower>;
  } // namespace OptimalPowerFlow
} // namespace GridKit
