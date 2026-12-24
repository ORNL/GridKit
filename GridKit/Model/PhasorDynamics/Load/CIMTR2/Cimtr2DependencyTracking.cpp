/**
 * @file Cimtr2DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CIMTR2 motor model.
 */

#include "Cimtr2Impl.hpp"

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
    int Cimtr2<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Cimtr2<DependencyTracking::Variable, long int>;
    template class Cimtr2<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
