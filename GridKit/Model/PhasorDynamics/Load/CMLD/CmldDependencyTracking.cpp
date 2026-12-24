/**
 * @file CmldDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CMLD load model.
 */

#include "CmldImpl.hpp"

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
    int Cmld<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Cmld<DependencyTracking::Variable, long int>;
    template class Cmld<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
