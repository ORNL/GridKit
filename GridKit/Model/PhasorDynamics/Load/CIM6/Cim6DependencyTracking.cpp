/**
 * @file Cim6DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CIM6 load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cim6Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cim6<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Cim6<DependencyTracking::Variable, long int>;
    template class Cim6<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Cim6, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
