/**
 * @file Cim5ptrDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CIM5PTR load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cim5ptrImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Cim5ptr<DependencyTracking::Variable, long int>;
    template class Cim5ptr<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Cim5ptr, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
