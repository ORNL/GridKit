/**
 * @file WtgtaDependencyTracking.cpp
 * @brief Dependency-tracking instantiations for the WTGTA model.
 */

#include "WtgtaImpl.hpp"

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
      int Wtgta<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      // Available template instantiations
      template class Wtgta<DependencyTracking::Variable, long int>;
      template class Wtgta<DependencyTracking::Variable, size_t>;

    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
