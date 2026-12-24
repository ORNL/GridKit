/**
 * @file Cim6DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CIM6 load model.
 */

#include "Cim6Impl.hpp"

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
    int Cim6<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Cim6<DependencyTracking::Variable, long int>;
    template class Cim6<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
