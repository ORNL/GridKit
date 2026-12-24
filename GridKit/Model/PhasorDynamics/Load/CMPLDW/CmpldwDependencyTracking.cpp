/**
 * @file CmpldwDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CMPLDW load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CmpldwImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cmpldw<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Cmpldw<DependencyTracking::Variable, long int>;
    template class Cmpldw<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Cmpldw, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
