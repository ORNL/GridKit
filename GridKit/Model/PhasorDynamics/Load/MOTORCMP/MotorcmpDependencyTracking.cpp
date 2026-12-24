/**
 * @file MotorcmpDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the MOTORCMP load model.
 */

#include "MotorcmpImpl.hpp"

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
    int Motorcmp<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Motorcmp<DependencyTracking::Variable, long int>;
    template class Motorcmp<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
