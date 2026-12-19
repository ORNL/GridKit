/**
 * @file WtgaraDependencyTracking.cpp
 * @brief Dependency-tracking instantiations for the WTGARA model.
 */

#include "WtgaraImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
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
      int Wtgara<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      // Available template instantiations
      template class Wtgara<DependencyTracking::Variable, long int>;
      template class Wtgara<DependencyTracking::Variable, size_t>;

    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
