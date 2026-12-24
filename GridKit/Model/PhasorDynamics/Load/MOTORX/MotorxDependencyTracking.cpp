/**
 * @file MotorxDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the MOTORX load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "MotorxImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Motorx<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Motorx<DependencyTracking::Variable, long int>;
    template class Motorx<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Motorx, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
