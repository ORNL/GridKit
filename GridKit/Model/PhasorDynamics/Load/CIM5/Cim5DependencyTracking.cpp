/**
 * @file Cim5DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CIM5 load model.
 */

#include "Cim5Impl.hpp"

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
    int Cim5<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Cim5<DependencyTracking::Variable, long int>;
    template class Cim5<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
