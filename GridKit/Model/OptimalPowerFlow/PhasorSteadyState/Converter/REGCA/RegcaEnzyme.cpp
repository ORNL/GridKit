/**
 * @file RegcaEnzyme.cpp
 * @brief Steady-state Regca instantiation for Enzyme.
 */

#include <GridKit/Model/OptimalPowerFlow/ComponentEnzyme.hpp>

#include "RegcaImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::evaluateGradient()
      {
        return ComponentT::evaluateGradient(*this);
      }

      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::evaluateJacobian()
      {
        return ComponentT::evaluateJacobian(*this);
      }

      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::evaluateHessian(RealT sigma)
      {
        return ComponentT::evaluateHessian(*this, sigma);
      }

      template class Regca<double, size_t>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
