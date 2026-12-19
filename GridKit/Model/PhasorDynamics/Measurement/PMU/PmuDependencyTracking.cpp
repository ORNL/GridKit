/**
 * @file PmuDependencyTracking.cpp
 * @brief Dependency-tracking instantiations for the PMU model.
 */

#include "PmuImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Measurement
    {
      /**
       * @brief Evaluate DependencyTracking::Variable Jacobian.
       *
       * @note Currently only used for testing.
       *
       * DependencyTracking::Variable stores the Jacobian as dependency maps,
       * updated during calls to evaluateResidual().
       *
       * @return int - error code, 0 = success
       */
      template <typename scalar_type, typename index_type>
      int Pmu<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      // Available template instantiations
      template class Pmu<DependencyTracking::Variable, long int>;
      template class Pmu<DependencyTracking::Variable, size_t>;

    } // namespace Measurement
  } // namespace PhasorDynamics
} // namespace GridKit
