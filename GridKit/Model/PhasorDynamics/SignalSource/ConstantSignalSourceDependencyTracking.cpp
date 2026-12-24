/**
 * @file ConstantSignalSourceDependencyTracking.cpp
 * @author Philip Fackler (facklerpw@ornl.gov)
 *
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ConstantSignalSourceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    // Available template instantiations
    template class ConstantSignalSource<DependencyTracking::Variable, long int>;
    template class ConstantSignalSource<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<ConstantSignalSource, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
