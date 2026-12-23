/**
 * @file LimitEnzyme.cpp
 * @brief Optimal power flow limit instantiations with Enzyme derivatives.
 */

#include <GridKit/Model/OptimalPowerFlow/ComponentEnzyme.hpp>

#include "LimitImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type, typename quantity_type>
    int Limit<scalar_type, index_type, quantity_type>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    template <typename scalar_type, typename index_type, typename quantity_type>
    int Limit<scalar_type, index_type, quantity_type>::evaluateHessian(RealT sigma)
    {
      return ComponentT::evaluateHessian(*this, sigma);
    }

    /// The value of a variable is linear
    template <>
    int Limit<double, size_t, VariableValue>::evaluateHessian(double)
    {
      return 0;
    }

    // Available template instantiations
    template class Limit<double, size_t, VariableValue>;
    template class Limit<double, size_t, VoltageMagnitude>;
    template class Limit<double, size_t, ActivePower>;
    template class Limit<double, size_t, ReactivePower>;
  } // namespace OptimalPowerFlow
} // namespace GridKit
