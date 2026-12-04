/**
 * @file GasLoadDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 */

#include "GasLoadImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Gas
    {
      /**
       * @brief Evaluate DependencyTracking::Variable Jacobian.
       *
       * @note Currently only used for testing.
       *
       * @return int - error code, 0 = success
       */
      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      // Available template instantiations
      template class GasLoad<DependencyTracking::Variable, long int>;
      template class GasLoad<DependencyTracking::Variable, size_t>;
    } // namespace Gas
  } // namespace PhasorDynamics
} // namespace GridKit
