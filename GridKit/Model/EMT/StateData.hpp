/**
 * @file StateData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Operating point of an EMT system.
 */

#pragma once

#include <cmath>
#include <cstddef>
#include <filesystem>
#include <format>
#include <iosfwd>
#include <map>
#include <stdexcept>
#include <string>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/InitialValue.hpp>
#include <GridKit/Utilities/Enum.hpp>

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

    /// A required scalar operating-point field is a single finite real constant.
    template <typename data_type, typename map_type>
    auto requireInitialReal(const Model::InitialValueReader<data_type, map_type>& values,
                            typename data_type::InitialValues                     key)
    {
      using RealT      = typename data_type::RealT;
      const auto value = values.read(key).value();
      if (value.values.size() != 1 || value.omega != ZERO<RealT>
          || value.values.front()[1] != ZERO<RealT> || !std::isfinite(value.values.front()[0]))
      {
        throw std::invalid_argument(
            std::format("Initial value '{}' must be one finite real constant", Utilities::enum_name(key)));
      }
      return value.values.front()[0];
    }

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
