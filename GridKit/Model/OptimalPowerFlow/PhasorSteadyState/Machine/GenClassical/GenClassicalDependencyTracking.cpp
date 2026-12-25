/**
 * @file GenClassicalDependencyTracking.cpp
 * @brief Steady-state GenClassical instantiation for DependencyTracking.
 */

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>

#include "GenClassicalImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      int GenClassical<scalar_type, index_type>::evaluateGradient()
      {
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int GenClassical<scalar_type, index_type>::evaluateJacobian()
      {
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int GenClassical<scalar_type, index_type>::evaluateHessian([[maybe_unused]] RealT sigma)
      {
        return 0;
      }

      template class GenClassical<DependencyTracking::Variable, size_t>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
