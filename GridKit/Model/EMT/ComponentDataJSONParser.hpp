/**
 * @file ComponentDataJSONParser.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief JSON parsing of EMT component data.
 */

#pragma once

#include <algorithm>
#include <format>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/Bus/BusData.hpp>
#include <GridKit/Model/EMT/ComponentRegistry.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace EMT
  {
    using json = nlohmann::json;

    /// Read a bus number, phase or signal ID.
    template <typename index_type>
    index_type readIndex(const json& value, std::string_view name)
    {
      if (!value.is_number_unsigned())
      {
        throw std::invalid_argument(
            std::format("{} must be a nonnegative integer", name));
      }
      return value.get<index_type>();
    }

    /// Omitted matrices are zero
    template <typename real_type, typename index_type>
    void from_json(const json& j, VectorFitData<real_type, index_type>& data)
    {
      for (const auto& [name, value] : j.items())
      {
        const auto key = Utilities::enum_cast<VectorFitParameters>(name);
        if (!key)
        {
          throw std::invalid_argument(std::format("unknown matrix '{}'", name));
        }
        switch (*key)
        {
        case VectorFitParameters::D:
          value.get_to(data.D);
          break;
        case VectorFitParameters::E:
          value.get_to(data.E);
          break;
        case VectorFitParameters::poles:
          value.get_to(data.poles);
          break;
        case VectorFitParameters::residues:
          value.get_to(data.residues);
          break;
        }
      }
    }

    /// Read a bus number or [bus, phase, ...] in terminal order.
    template <typename index_type>
    void from_json(const json& j, PortData<index_type>& port)
    {
      if (!j.is_array())
      {
        port = {readIndex<index_type>(j, "bus"), {}};
        return;
      }
      if (j.size() < 2)
      {
        throw std::invalid_argument("Expected a bus and at least one phase");
      }
      port = {readIndex<index_type>(j.at(0), "bus"), {}};
      for (size_t i = 1; i < j.size(); ++i)
      {
        port.phases.push_back(readIndex<index_type>(j.at(i), "phase"));
      }
    }

    /// A case names the ports and parameters declared by the model.
    template <typename real_type, typename index_type>
    void from_json(const json& j, DeviceData<real_type, index_type>& device)
    {
      using RegistryT = ComponentRegistry<real_type, index_type>;

      j.at("class").get_to(device.device_class);
      j.at("id").get_to(device.disambiguation_string);
      const auto& entry  = RegistryT::instance().at(device.device_class);
      const auto  params = j.value("params", json::object());
      for (const auto& [name, value] : params.items())
      {
        if (!entry.parameters.contains(name))
        {
          throw std::invalid_argument(
              std::format("{}: invalid parameter '{}'", device.label(), name));
        }
        auto& parameter = device.parameters[name];
        if (value.is_string())
        {
          parameter = value.get<std::string>();
        }
        else if (value.is_boolean())
        {
          parameter = value.get<bool>();
        }
        else if (value.is_number_unsigned())
        {
          parameter = value.get<index_type>();
        }
        else if (value.is_number())
        {
          parameter = value.get<real_type>();
        }
        else if (value.is_array() && std::ranges::all_of(value, &json::is_number_unsigned))
        {
          parameter = value.get<std::vector<index_type>>();
        }
        else if (value.is_array() && std::ranges::all_of(value, &json::is_number))
        {
          parameter = value.get<std::vector<real_type>>();
        }
        else if (value.is_array() && !value.empty() && value.front().is_array()
                 && !value.front().empty() && std::ranges::all_of(value, [width = value.front().size()](const json& row)
                                                                  { return row.is_array() && row.size() == width
                                                                           && std::ranges::all_of(row, &json::is_number); }))
        {
          parameter = value.get<Matrix<real_type>>();
        }
        else if (value.is_array() && std::ranges::all_of(value, &json::is_object))
        {
          parameter = value.get<std::vector<VectorFitData<real_type, index_type>>>();
        }
        else if (value.is_object())
        {
          parameter = value.get<VectorFitData<real_type, index_type>>();
        }
        else
        {
          throw std::invalid_argument(
              std::format("{}: invalid value for '{}'", device.label(), name));
        }
      }

      const auto ports = j.value("ports", json::object());
      for (const auto& [name, value] : ports.items())
      {
        if (entry.buses.contains(name))
        {
          value.get_to(device.buses[name]);
        }
        else if (entry.inputs.contains(name))
        {
          device.signal_inputs[name] = readIndex<index_type>(value, name);
        }
        else if (entry.outputs.contains(name))
        {
          device.signal_outputs[name] = readIndex<index_type>(value, name);
        }
        else
        {
          throw std::invalid_argument(
              std::format("{}: invalid port '{}'", device.label(), name));
        }
      }
    }

    /// Read the bus number, number of phases and base voltage.
    template <typename real_type, typename index_type>
    void from_json(const json& j, BusData<real_type, index_type>& bus)
    {
      j.at("class").get_to(bus.device_class);
      bus.bus_id                = readIndex<index_type>(j.at("number"), "bus");
      bus.disambiguation_string = std::to_string(bus.bus_id);
      if (bus.device_class != BUS_MANIFEST.class_name
          || !j.value("ports", json::object()).empty())
      {
        throw std::invalid_argument(
            std::format("{}: expected a bus without ports", bus.label()));
      }
      for (const auto& [name, value] : j.at("params").items())
      {
        const auto key = Utilities::enum_cast<BusParameters>(name);
        if (!key)
        {
          throw std::invalid_argument(
              std::format("{}: invalid parameter '{}'", bus.label(), name));
        }
        if (*key == BusParameters::num_phases)
        {
          bus.parameters[*key] = readIndex<index_type>(value, name);
        }
        else
        {
          bus.parameters[*key] = value.get<real_type>();
        }
      }
    }
  } // namespace EMT
} // namespace GridKit
