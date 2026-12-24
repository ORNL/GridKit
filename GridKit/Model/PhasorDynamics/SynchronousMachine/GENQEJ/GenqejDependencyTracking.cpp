/**
 * @file GenqejDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENQEJ machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenqejImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Genqej<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Genqej<DependencyTracking::Variable, long int>;
    template class Genqej<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Genqej, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
