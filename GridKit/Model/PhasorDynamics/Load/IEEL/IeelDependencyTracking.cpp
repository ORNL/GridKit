/**
 * @file IeelDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the IEEL load model.
 */

#include "IeelImpl.hpp"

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
    int Ieel<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Ieel<DependencyTracking::Variable, long int>;
    template class Ieel<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
