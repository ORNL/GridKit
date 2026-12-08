/**
 * @file TapControllerDependencyTracking.cpp
 * @brief Dependency-tracking instantiations for the tap controller model.
 */

#include "TapControllerImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /**
       * @brief Evaluate DependencyTracking::Variable Jacobian.
       *
       * @note Currently only used for testing.
       *
       * DependencyTracking::Variable stores the Jacobian as dependency maps,
       * updated during calls to evaluateResidual().
       */
      template <typename scalar_type, typename index_type>
      int TapController<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      // Available template instantiations
      template class TapController<DependencyTracking::Variable, long int>;
      template class TapController<DependencyTracking::Variable, size_t>;

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
