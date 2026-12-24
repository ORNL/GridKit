/**
 * @file MotorcmpDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the MOTORCMP load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "MotorcmpImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Motorcmp<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Motorcmp<DependencyTracking::Variable, long int>;
    template class Motorcmp<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Motorcmp, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
