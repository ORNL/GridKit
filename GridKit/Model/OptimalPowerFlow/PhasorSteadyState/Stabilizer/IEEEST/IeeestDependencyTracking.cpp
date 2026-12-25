/**
 * @file IeeestDependencyTracking.cpp
 * @brief Steady-state Ieeest instantiation for DependencyTracking.
 */

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>

#include "IeeestImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::evaluateJacobian()
      {
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::evaluateHessian([[maybe_unused]] RealT sigma)
      {
        return 0;
      }

      template class Ieeest<DependencyTracking::Variable, size_t>;
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
