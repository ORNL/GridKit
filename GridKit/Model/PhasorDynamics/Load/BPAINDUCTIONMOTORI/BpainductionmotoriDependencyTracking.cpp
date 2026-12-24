/**
 * @file BpainductionmotoriDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the BPAINDUCTIONMOTORI load model.
 */

#include "BpainductionmotoriImpl.hpp"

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
    int Bpainductionmotori<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Bpainductionmotori<DependencyTracking::Variable, long int>;
    template class Bpainductionmotori<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
