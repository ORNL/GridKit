/**
 * @file MotorcDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the MOTORC load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "MotorcImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Motorc<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Motorc<DependencyTracking::Variable, long int>;
    template class Motorc<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Motorc, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
