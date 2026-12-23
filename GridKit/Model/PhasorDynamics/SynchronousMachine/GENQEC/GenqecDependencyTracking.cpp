/**
 * @file GenqecDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENQEC machine model.
 */

#include "GenqecImpl.hpp"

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
    int Genqec<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Genqec<DependencyTracking::Variable, long int>;
    template class Genqec<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
