/**
 * @file SignalObjectiveDependencyTracking.cpp
 * @brief Signal objective for dependency tracking.
 */

#include "SignalObjectiveImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::evaluateHessian()
    {
      throw Utilities::NotImplementedError(__func__);
    }

    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::evaluateIntegrandJacobian()
    {
      throw Utilities::NotImplementedError(__func__);
    }

    // Available template instantiations
    template class SignalObjective<DependencyTracking::Variable, long int>;
    template class SignalObjective<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
