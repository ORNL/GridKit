/**
 * @file StateJSONParser.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Initial values of an EMT system from a state file.
 */

#pragma once

#include <cmath>
#include <format>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/ComponentLibrary.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using json = nlohmann::json;

    /// Read a vector of constants or a vector of peak phasors.
    template <typename RealT>
    InitialValue<RealT> readInitialValue(const json& entries, RealT omega, const std::string& id, const std::string& name)
    {
      if (!entries.is_array() || entries.empty())
      {
        throw std::invalid_argument(std::format("{}: '{}' needs a nonempty array", id, name));
      }
      const auto number = [&](const json& value)
      {
        if (!value.is_number() || !std::isfinite(value.get<RealT>()))
        {
          throw std::invalid_argument(std::format("{}: '{}' needs finite numbers", id, name));
        }
        return value.get<RealT>();
      };

      InitialValue<RealT> result;
      if (entries.front().is_array())
      {
        if (omega == ZERO<RealT>)
        {
          throw std::invalid_argument(std::format("{}: '{}' needs the frequency of the state", id, name));
        }
        result.omega = omega;
      }
      for (const auto& entry : entries)
      {
        if (result.omega == ZERO<RealT>)
        {
          result.values.emplace_back(number(entry));
        }
        else
        {
          if (!entry.is_array() || entry.size() != 2)
          {
            throw std::invalid_argument(std::format("{}: '{}' needs pairs of real and imaginary parts", id, name));
          }
          result.values.emplace_back(number(entry[0]), number(entry[1]));
        }
      }
      return result;
    }

    /// Each bus and device supplies exactly the initial values in its manifest.
    template <typename RealT, typename IdxT>
    void applyState(const json& state, SystemModelData<RealT, IdxT>& data)
    {
      RealT omega = ZERO<RealT>;
      if (state.contains("frequency"))
      {
        const auto& frequency = state.at("frequency");
        if (!frequency.is_number())
        {
          throw std::invalid_argument("State frequency must be a number in Hz");
        }
        omega = TWO<RealT> * std::numbers::pi_v<RealT> * frequency.template get<RealT>();
        if (!std::isfinite(omega) || omega <= ZERO<RealT>)
        {
          throw std::invalid_argument("State frequency must be finite and positive");
        }
      }

      using Values    = std::map<std::string, InitialValue<RealT>>;
      const auto read = [&](const char* section, const auto& devices)
      {
        if (!state.contains(section) || !state.at(section).is_object() || state.at(section).size() != devices.size())
        {
          throw std::invalid_argument(std::format("State '{}' must contain each case entry exactly once", section));
        }
        const auto&                   entries = state.at(section);
        std::map<std::string, Values> result;
        for (const auto& device : devices)
        {
          if (!entries.contains(device.id) || !entries.at(device.id).is_object())
          {
            throw std::invalid_argument(std::format("Missing initial values for {} in '{}'", device.id, section));
          }
          const auto& values  = entries.at(device.id);
          auto&       initial = result[device.id];
          bool        found   = false;
          ComponentLibrary<RealT, IdxT>::forEach(
              [&](auto, const auto& manifest)
              {
                if (manifest.class_name != device.device_class)
                {
                  return;
                }
                found = true;
                for (const auto& entry : manifest.initial_values)
                {
                  const std::string name(entry.name());
                  if (!values.contains(name))
                  {
                    throw std::invalid_argument(std::format("{}: missing initial value '{}'", device.id, name));
                  }
                  initial.emplace(name, readInitialValue(values.at(name), omega, device.id, name));
                }
              });
          if (!found)
          {
            throw std::invalid_argument(std::format("{}: unknown class '{}'", device.id, device.device_class));
          }
          for (const auto& [name, value] : values.items())
          {
            if (!initial.contains(name))
            {
              throw std::invalid_argument(std::format("{}: unknown initial value '{}'", device.id, name));
            }
          }
        }
        return result;
      };

      auto buses   = read("buses", data.buses);
      auto devices = read("devices", data.devices);

      // Install a new operating point only after the entire state file has passed validation.
      for (auto& bus : data.buses)
      {
        bus.initial_values.swap(buses.at(bus.id));
      }
      for (auto& device : data.devices)
      {
        device.initial_values.swap(devices.at(device.id));
      }
      data.has_state = true;
    }
  } // namespace EMT
} // namespace GridKit
