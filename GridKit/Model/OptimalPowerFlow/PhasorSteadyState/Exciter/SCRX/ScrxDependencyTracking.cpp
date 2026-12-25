/**
 * @file ScrxDependencyTracking.cpp
 * @brief Steady-state Scrx instantiation for DependencyTracking.
 */

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>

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
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::evaluateHessian([[maybe_unused]] RealT sigma)
      {
        return 0;
      }

      template class Scrx<DependencyTracking::Variable, size_t>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
