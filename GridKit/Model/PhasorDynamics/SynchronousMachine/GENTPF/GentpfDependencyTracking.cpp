/**
 * @file GentpfDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENTPF machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GentpfImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gentpf<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Gentpf<DependencyTracking::Variable, long int>;
    template class Gentpf<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Gentpf, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
