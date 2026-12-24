/**
 * @file GenqejDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENQEJ machine model.
 */

#include "GenqejImpl.hpp"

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
    int Genqej<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Genqej<DependencyTracking::Variable, long int>;
    template class Genqej<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
