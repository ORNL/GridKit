/**
 * @file SystemModelDataJSONParser.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief JSON parsing of EMT cases and states.
 */

#pragma once

#include <cmath>
#include <format>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/ComponentDataJSONParser.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorDataJSONParser.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace EMT
  {
    using json = nlohmann::json;

    /// JSON parser function implementation for the `SystemModelData` type
    ///
    /// See `INPUT_FORMAT.md` for more information
    template <typename real_type, typename index_type>
    void from_json(const json& j, SystemModelData<real_type, index_type>& sm)
    {
      const auto& params = j.at("params");
      params.at("freq_base").get_to(sm.freq_base);
      params.at("va_base").get_to(sm.va_base);

      j.at("buses").get_to(sm.bus);
      j.at("devices").get_to(sm.device);
      if (j.contains("signals"))
      {
        j.at("signals").get_to(sm.signals);
      }
      sm.checkConnections();
    }

    /// Read a vector of constants or a vector of peak phasors of angular frequency `omega`.
    template <typename real_type>
    InitialValue<real_type> readInitialValue(const json&        entries,
                                             real_type          omega,
                                             const std::string& name)
    {
      using RealT       = real_type;
      const auto number = [&name](const json& value)
      {
        if (!value.is_number() || !std::isfinite(value.get<RealT>()))
        {
          throw std::invalid_argument(std::format("{} needs finite numbers", name));
        }
        return value.get<RealT>();
      };

      InitialValue<RealT> result;
      if (!entries.is_array() || entries.empty())
      {
        throw std::invalid_argument(std::format("{} needs a nonempty array", name));
      }
      if (entries.front().is_array())
      {
        result.omega = omega;
        if (omega == ZERO<RealT>)
        {
          throw std::invalid_argument(
              std::format("{} needs the frequency of the state", name));
        }
      }
      for (const auto& entry : entries)
      {
        if (result.omega == ZERO<RealT>)
        {
          result.values.push_back({number(entry), ZERO<RealT>});
        }
        else if (entry.is_array() && entry.size() == 2)
        {
          result.values.push_back({number(entry[0]), number(entry[1])});
        }
        else
        {
          throw std::invalid_argument(
              std::format("{} needs pairs of real and imaginary parts", name));
        }
      }
      return result;
    }

    template <typename RealT>
    RealT stateFrequency(const json& frequency)
    {
      const RealT omega = TWO<RealT> * std::numbers::pi_v<RealT> * frequency.get<RealT>();
      if (!std::isfinite(omega) || omega <= ZERO<RealT>)
        throw std::invalid_argument("State frequency must be finite and positive");
      return omega;
    }

    template <typename RealT, typename IdxT>
    void applyBusState(const json& values, RealT omega, BusData<RealT, IdxT>& bus)
    {
      if (!values.is_object() || values.size() != 1 || !values.contains("v"))
      {
        throw std::invalid_argument(
            std::format("{}: expected initial voltage 'v'", bus.label()));
      }
      bus.initial_values[BusInitialValues::v] =
          readInitialValue(values.at("v"), omega, bus.label() + ": 'v'");
    }

    template <typename RealT, typename IdxT>
    void applyDeviceState(const json& values, RealT omega, DeviceData<RealT, IdxT>& device)
    {
      const auto& entry = ComponentRegistry<RealT, IdxT>::instance().at(device.device_class);
      if (!values.is_object())
      {
        throw std::invalid_argument(
            std::format("{}: expected initial values", device.label()));
      }
      device.initial_values.clear();
      for (const auto& [name, value] : values.items())
      {
        if (!entry.initial_values.contains(name))
        {
          throw std::invalid_argument(
              std::format("{}: invalid initial value '{}'", device.label(), name));
        }
        device.initial_values[name] =
            readInitialValue(value,
                             omega,
                             std::format("{}: '{}'",
                                         device.label(),
                                         name));
      }
      for (const auto name : entry.required)
      {
        if (!device.initial_values.contains(name))
        {
          throw std::invalid_argument(
              std::format("{}: missing initial value '{}'", device.label(), name));
        }
      }
    }

    /// Set the initial values of every bus and device, keyed by case number and case id. A rejected state changes nothing.
    template <typename real_type, typename index_type>
    void applyState(const json& state, SystemModelData<real_type, index_type>& sm)
    {
      using RealT = real_type;
      RealT omega = ZERO<RealT>;
      if (state.contains("frequency"))
      {
        omega = stateFrequency<RealT>(state.at("frequency"));
      }

      auto        applied = sm;
      const auto& buses   = state.at("buses");
      const auto& devices = state.at("devices");
      if (!buses.is_object() || !devices.is_object()
          || buses.size() != sm.bus.size() || devices.size() != sm.device.size())
      {
        throw std::invalid_argument("A state must contain each bus and device exactly once");
      }
      for (auto& bus : applied.bus)
        applyBusState(buses.at(std::to_string(bus.bus_id)), omega, bus);
      for (auto& device : applied.device)
        applyDeviceState(devices.at(device.disambiguation_string), omega, device);
      applied.checkConnections();
      sm = std::move(applied);
    }
  } // namespace EMT
} // namespace GridKit
