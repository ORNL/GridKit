/**
 * @file StateData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Operating point of an EMT system.
 */

#pragma once

#include <cstddef>
#include <filesystem>
#include <iosfwd>
#include <map>
#include <string>

#include <GridKit/Model/EMT/InitialValue.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Initial voltage of a bus
    template <typename real_type>
    struct BusState
    {
      InitialValue<real_type> v;
    };

    /// Initial values of a device by name
    template <typename real_type>
    using DeviceState = std::map<std::string, InitialValue<real_type>, std::less<>>;

    /// Operating point keyed by case bus number and device ID
    template <typename real_type = double, typename index_type = size_t>
    struct StateData
    {
      std::map<index_type, BusState<real_type>>     buses;
      std::map<std::string, DeviceState<real_type>> devices;
    };

    StateData<> parseState(std::istream& stream);
    StateData<> parseState(const std::filesystem::path& file);
  } // namespace EMT
} // namespace GridKit
