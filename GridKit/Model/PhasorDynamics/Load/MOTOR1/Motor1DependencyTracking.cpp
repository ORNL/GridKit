/**
 * @file Motor1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the MOTOR1 motor model.
 */

#include "Motor1Impl.hpp"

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
    int Motor1<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Motor1<DependencyTracking::Variable, long int>;
    template class Motor1<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
