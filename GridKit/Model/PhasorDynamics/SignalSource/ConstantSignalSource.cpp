
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ConstantSignalSourceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    // Available template instantiations
    template class ConstantSignalSource<double, long int>;
    template class ConstantSignalSource<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<ConstantSignalSource, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
