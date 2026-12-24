/**
 * @file CimwDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CIMW load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CimwImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cimw<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Cimw<DependencyTracking::Variable, long int>;
    template class Cimw<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Cimw, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
