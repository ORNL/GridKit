/**
 * @file Perc1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the PERC1 load model.
 */

#include "Perc1Impl.hpp"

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
    int Perc1<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Perc1<DependencyTracking::Variable, long int>;
    template class Perc1<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
