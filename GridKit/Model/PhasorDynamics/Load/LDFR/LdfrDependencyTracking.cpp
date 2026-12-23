/**
 * @file LdfrDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LDFR load model.
 */

#include "LdfrImpl.hpp"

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
    int Ldfr<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Ldfr<DependencyTracking::Variable, long int>;
    template class Ldfr<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
