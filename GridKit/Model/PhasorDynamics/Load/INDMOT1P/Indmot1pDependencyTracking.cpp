/**
 * @file Indmot1pDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the INDMOT1P load model.
 */

#include "Indmot1pImpl.hpp"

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
    int Indmot1p<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Indmot1p<DependencyTracking::Variable, long int>;
    template class Indmot1p<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
