/**
 * @file GentraDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENTRA machine model.
 */

#include "GentraImpl.hpp"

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
    int Gentra<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Gentra<DependencyTracking::Variable, long int>;
    template class Gentra<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
