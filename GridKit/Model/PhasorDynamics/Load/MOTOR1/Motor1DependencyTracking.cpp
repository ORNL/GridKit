/**
 * @file Motor1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the MOTOR1 motor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Motor1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Motor1<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Motor1<DependencyTracking::Variable, long int>;
    template class Motor1<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Motor1, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
