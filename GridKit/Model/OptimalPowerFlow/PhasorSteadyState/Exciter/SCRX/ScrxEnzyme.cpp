/**
 * @file ScrxEnzyme.cpp
 * @brief Steady-state Scrx instantiation for Enzyme.
 */

#include <GridKit/Model/OptimalPowerFlow/ComponentEnzyme.hpp>

#include "ScrxImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::evaluateJacobian()
      {
        return ComponentT::evaluateJacobian(*this);
      }

      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::evaluateHessian(RealT sigma)
      {
        return ComponentT::evaluateHessian(*this, sigma);
      }

      template class Scrx<double, size_t>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
