/**
 * @file CimwDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CIMW load model.
 */

#include "CimwImpl.hpp"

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
    int Cimw<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Cimw<DependencyTracking::Variable, long int>;
    template class Cimw<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
