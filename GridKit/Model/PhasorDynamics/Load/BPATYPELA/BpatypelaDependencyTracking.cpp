/**
 * @file BpatypelaDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the BPATYPELA load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpatypelaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Bpatypela<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Bpatypela<DependencyTracking::Variable, long int>;
    template class Bpatypela<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Bpatypela, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
