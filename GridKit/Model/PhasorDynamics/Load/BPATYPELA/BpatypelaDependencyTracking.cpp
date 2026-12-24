/**
 * @file BpatypelaDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the BPATYPELA load model.
 */

#include "BpatypelaImpl.hpp"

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
    int Bpatypela<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Bpatypela<DependencyTracking::Variable, long int>;
    template class Bpatypela<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
