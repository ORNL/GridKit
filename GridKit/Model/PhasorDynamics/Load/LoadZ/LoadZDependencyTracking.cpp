
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LoadZImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Evaluate DependencyTracking::Variable Jacobian.
     *
     * @note Currently only used for testing.
     *
     * DependencyTracking::Variable stores the Jacobian as dependency maps,
     * updated during calls to evaluateResidual().
     *
     * @return int - error code, 0 = success
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    // Available template instantiations
    template class LoadZ<DependencyTracking::Variable, long int>;
    template class LoadZ<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<LoadZ, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
