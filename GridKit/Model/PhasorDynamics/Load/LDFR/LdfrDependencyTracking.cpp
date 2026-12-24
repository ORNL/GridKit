/**
 * @file LdfrDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LDFR load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LdfrImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ldfr<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Ldfr<DependencyTracking::Variable, long int>;
    template class Ldfr<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Ldfr, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
