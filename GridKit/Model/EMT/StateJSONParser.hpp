/**
 * @file StateJSONParser.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Initial values of an EMT system from a state file.
 */

#pragma once

#include <cmath>
#include <format>
#include <numbers>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>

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

    /// Read a model's initial values by their declared names.
    template <typename DataT, typename RealT>
    auto readInitialValues(const json& values, RealT omega, const std::string& id, const DataT& data)
    {
      decltype(data.initial_values) initial;
      for (const auto& [name, value] : values.items())
      {
        const auto key = Utilities::enumKey<typename DataT::InitialValues>(name, "initial value", id);
        initial.emplace(key, readInitialValue(value, omega, id, name));
      }
      try
      {
        data.validateInitialValues(initial);
      }
      catch (const std::invalid_argument& error)
      {
        throw std::invalid_argument(std::format("{}: {}", id, error.what()));
      }
      return initial;
    }

    /// Check each bus and device against its case parameters before installing the state.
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

      const auto read = [&](const char* section, const auto& devices)
      {
        if (!state.contains(section) || !state.at(section).is_object() || state.at(section).size() != devices.size())
        {
          throw std::invalid_argument(std::format("State '{}' must contain each case entry exactly once", section));
        }
        using ValuesT                = typename ComponentLibrary<RealT, IdxT>::InitialValuesT;
        const auto&          entries = state.at(section);
        std::vector<ValuesT> result;
        result.reserve(devices.size());
        for (const auto& device : devices)
        {
          if (!entries.contains(device.id) || !entries.at(device.id).is_object())
          {
            throw std::invalid_argument(std::format("Missing initial values for {} in '{}'", device.id, section));
          }
          const auto& values = entries.at(device.id);
          std::visit([&](const auto& model)
                     { result.emplace_back(readInitialValues(values, omega, device.id, model)); },
                     device.model);
        }
        return result;
      };

      auto buses   = read("buses", data.buses);
      auto devices = read("devices", data.devices);

      // Install a new operating point only after the entire state file has passed validation.
      const auto install = [](auto& entries, auto& values)
      {
        for (size_t i = 0; i < entries.size(); ++i)
        {
          std::visit([&](auto& model)
                     { model.initial_values.swap(std::get<decltype(model.initial_values)>(values[i])); },
                     entries[i].model);
        }
      };
      install(data.buses, buses);
      install(data.devices, devices);
      data.has_state = true;
    }
  } // namespace EMT
} // namespace GridKit
