/**
 * @file Ld1pacDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LD1PAC load model.
 */

#include "Ld1pacImpl.hpp"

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
    int Ld1pac<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Ld1pac<DependencyTracking::Variable, long int>;
    template class Ld1pac<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
