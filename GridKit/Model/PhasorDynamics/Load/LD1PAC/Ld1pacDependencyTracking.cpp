/**
 * @file Ld1pacDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LD1PAC load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ld1pacImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ld1pac<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Ld1pac<DependencyTracking::Variable, long int>;
    template class Ld1pac<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Ld1pac, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
