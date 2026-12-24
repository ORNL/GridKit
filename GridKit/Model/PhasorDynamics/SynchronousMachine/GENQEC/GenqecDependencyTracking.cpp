/**
 * @file GenqecDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENQEC machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenqecImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Genqec<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Genqec<DependencyTracking::Variable, long int>;
    template class Genqec<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Genqec, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
