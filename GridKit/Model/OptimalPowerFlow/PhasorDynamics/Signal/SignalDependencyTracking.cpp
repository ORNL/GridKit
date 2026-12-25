/**
 * @file SignalDependencyTracking.cpp
 * @brief Steady-state Signal instantiation for DependencyTracking.
 */

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>

#include "SignalImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorDynamics
    {
      template <typename scalar_type, typename index_type>
      int Signal<scalar_type, index_type>::evaluateJacobian()
      {
        return 0;
      }

      template class Signal<DependencyTracking::Variable, size_t>;
    } // namespace PhasorDynamics
  } // namespace OptimalPowerFlow
} // namespace GridKit
