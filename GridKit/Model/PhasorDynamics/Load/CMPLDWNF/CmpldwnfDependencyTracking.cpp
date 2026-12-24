/**
 * @file CmpldwnfDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CMPLDWNF load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CmpldwnfImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cmpldwnf<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Cmpldwnf<DependencyTracking::Variable, long int>;
    template class Cmpldwnf<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Cmpldwnf, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
