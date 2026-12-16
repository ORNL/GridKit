#pragma once

#include <array>
#include <stdexcept>
#include <string>

#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>

namespace GridKit
{
  namespace CoSim
  {
    /// Extract connection information before passing the remaining events to the parser.
    inline nlohmann::json takeConnection(nlohmann::json& study)
    {
      auto& events = study.at("events");
      if (!events.is_array())
      {
        throw std::invalid_argument("Expected an array of events");
      }
      nlohmann::json connection;
      for (auto it = events.begin(); it != events.end();)
      {
        if (it->at("type") != "connect")
        {
          ++it;
          continue;
        }
        if (!connection.is_null() || it->at("time").get<double>() != 0.0)
        {
          throw std::invalid_argument("Expected exactly one connect event at time zero");
        }
        connection = *it;
        it         = events.erase(it);
      }
      if (connection.is_null())
      {
        throw std::invalid_argument("Missing connect event");
      }
      return connection;
    }

    /// Extract real, imaginary tag name pairs from a string.
    inline std::array<std::string, 2> tagNames(const std::string& tags)
    {
      const auto comma = tags.find(',');
      if (comma == std::string::npos || comma != tags.rfind(','))
      {
        throw std::invalid_argument("Expected two comma-separated tags");
      }
      return {tags.substr(0, comma), tags.substr(comma + 1)};
    }

    /// Locate a bus inside of a system model by bus ID.
    template <typename real_type, typename index_type>
    const PhasorDynamics::BusData<real_type, index_type>* findBusData(
        const PhasorDynamics::SystemModelData<real_type, index_type>& data,
        index_type                                                    id)
    {
      for (const auto& bus : data.bus)
      {
        if (bus.bus_id == id)
        {
          return &bus;
        }
      }
      for (const auto& subsystem : data.subsystems)
      {
        if (const auto* bus = findBusData(subsystem, id))
        {
          return bus;
        }
      }
      return nullptr;
    }

    /// Locate bus signals inside of a system model by bus ID.
    template <typename real_type, typename index_type>
    std::array<index_type, 2> inputSignalIds(
        const PhasorDynamics::SystemModelData<real_type, index_type>& data,
        index_type                                                    id,
        bool                                                          server)
    {
      const auto* bus = findBusData(data, id);
      using BusType   = typename PhasorDynamics::BusData<real_type, index_type>::BusType;
      if (!bus
          || bus->bus_type
                 != (server ? BusType::SIGNAL_VOLTAGE_IN : BusType::SIGNAL_VOLTAGE_OUT))
      {
        throw std::invalid_argument(
            "Interface bus must be SignalVoltageIn on the server or SignalVoltageOut on the client");
      }
      using Input     = PhasorDynamics::BusSignalInputs;
      const auto real = server ? Input::vr : Input::ir;
      const auto imag = server ? Input::vi : Input::ii;
      if (!bus->signal_inputs.contains(real) || !bus->signal_inputs.contains(imag))
      {
        throw std::invalid_argument(
            "Interface bus is missing a required input signal port");
      }
      return {bus->signal_inputs.at(real), bus->signal_inputs.at(imag)};
    }
  } // namespace CoSim
} // namespace GridKit
