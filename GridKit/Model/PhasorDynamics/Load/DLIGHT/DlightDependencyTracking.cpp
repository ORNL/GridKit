/**
 * @file DlightDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the DLIGHT load model.
 */

#include "DlightImpl.hpp"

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
    int Dlight<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Dlight<DependencyTracking::Variable, long int>;
    template class Dlight<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
