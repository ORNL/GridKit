/**
 * @file CmpldwgDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CMPLDWG load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CmpldwgImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cmpldwg<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Cmpldwg<DependencyTracking::Variable, long int>;
    template class Cmpldwg<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Cmpldwg, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
