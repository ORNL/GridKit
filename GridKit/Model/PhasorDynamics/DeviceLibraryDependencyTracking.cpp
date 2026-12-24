#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>

#include "DeviceLibraryImpl.hpp"

namespace GridKit::PhasorDynamics
{
  template std::span<const DeviceEntry<DependencyTracking::Variable, size_t>> deviceLibrary<DependencyTracking::Variable, size_t>();
} // namespace GridKit::PhasorDynamics
