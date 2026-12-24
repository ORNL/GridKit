
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "FunctionSignalSourceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    // Available template instantiations
    template class FunctionSignalSource<double, long int>;
    template class FunctionSignalSource<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<FunctionSignalSource, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
