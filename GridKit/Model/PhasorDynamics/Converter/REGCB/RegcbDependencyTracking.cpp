/**
 * @file RegcbDependencyTracking.cpp
 * @brief Dependency-tracking instantiations for the REGCB converter model.
 */

#include "RegcbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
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
      int Regcb<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      // Available template instantiations
      template class Regcb<DependencyTracking::Variable, long int>;
      template class Regcb<DependencyTracking::Variable, size_t>;

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
