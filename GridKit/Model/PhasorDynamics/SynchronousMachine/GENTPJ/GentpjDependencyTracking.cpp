/**
 * @file GentpjDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENTPJ machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GentpjImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gentpj<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Gentpj<DependencyTracking::Variable, long int>;
    template class Gentpj<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Gentpj, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
