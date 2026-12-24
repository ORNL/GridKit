/**
 * @file ExtlDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXTL load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ExtlImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Extl<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Extl<DependencyTracking::Variable, long int>;
    template class Extl<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Extl, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
