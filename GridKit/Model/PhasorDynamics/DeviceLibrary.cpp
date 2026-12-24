#include <stdexcept>

#include <GridKit/Utilities/Logger/Logger.hpp>

#include "DeviceIndex.hpp"
#include "DeviceLibraryImpl.hpp"

namespace GridKit::PhasorDynamics
{
  template std::span<const DeviceEntry<double, size_t>> deviceLibrary<double, size_t>();

  const DeviceManifest& findManifest(std::string_view name)
  {
    const auto index = deviceIndex<double, size_t>(name);
    if (!index)
    {
      Utilities::Logger::error() << "Invalid device class: \"" << name
                                 << "\". Check the list of devices in the input file.\n";
      throw std::runtime_error("JSON parser failed");
    }
    return deviceLibrary<double, size_t>()[*index].manifest;
  }
} // namespace GridKit::PhasorDynamics
