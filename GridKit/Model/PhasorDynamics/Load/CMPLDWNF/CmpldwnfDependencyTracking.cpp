/**
 * @file CmpldwnfDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CMPLDWNF load model.
 */

#include "CmpldwnfImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Assemble the Jacobian from the dependency maps
     *
     * @note Currently only used for testing.
     */
    template <typename scalar_type, typename index_type>
    int Cmpldwnf<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Cmpldwnf<DependencyTracking::Variable, long int>;
    template class Cmpldwnf<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
