#pragma once

#include <cstddef>
#include <filesystem>
#include <map>
#include <string>

#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Model::DeviceState;

    template <typename real_type>
    struct BusState
    {
      real_type Vr;
      real_type Vi;
    };

    /// Operating point keyed by case bus number and device ID, independent of partitioning.
    template <typename real_type = double, typename index_type = std::size_t>
    struct StateData
    {
      std::map<index_type, BusState<real_type>>     buses;
      std::map<std::string, DeviceState<real_type>> devices;
    };

    StateData<> parseState(const std::filesystem::path& file);
  } // namespace PhasorDynamics
} // namespace GridKit
