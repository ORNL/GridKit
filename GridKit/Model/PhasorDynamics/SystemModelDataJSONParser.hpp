#pragma once

#include <format>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/Bus/BusDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorDataJSONParser.hpp>
#include <GridKit/Model/VariableMonitor.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using json = nlohmann::json;
    using Log  = ::GridKit::Utilities::Logger;

    template <typename RealT, typename IdxT>
    void parseSystemContents(const json& j, SystemModelData<RealT, IdxT>& sm);

    /// JSON parser function implementation for the `SystemModelData` type
    ///
    /// See the `README.md` in `GridKit/Model/PhasorDynamics` for more information
    template <typename RealT = double, typename IdxT = size_t>
    void from_json(const json& j, SystemModelData<RealT, IdxT>& sm)
    {
      auto header = j.at("header");

      if (header.contains("format_version"))
      {
        header.at("format_version").get_to(sm.format_version);
      }

      if (header.contains("format_revision"))
      {
        header.at("format_revision").get_to(sm.format_revision);
      }

      header.at("case_name").get_to(sm.case_name);

      if (header.contains("case_date_time"))
      {
        header.at("case_date_time").get_to(sm.case_date_time);
      }

      header.at("case_description").get_to(sm.case_description);
      header.at("case_comments").get_to(sm.case_comments);

      const auto& params = j.at("params");
      params.at("freq_base").get_to(sm.freq_base);
      params.at("va_base").get_to(sm.va_base);

      parseSystemContents(j, sm);
    }

    /// Parse buses, signals, devices and subsystems of a system or subsystem
    template <typename RealT, typename IdxT>
    void parseSystemContents(const json& j, SystemModelData<RealT, IdxT>& sm)
    {
      /// Gets all electrical buses
      j.at("buses").get_to(sm.bus);

      /// Gets all signal connectors (allows for systems without signals)
      if (j.contains("signals"))
      {
        j.at("signals").get_to(sm.signal);
      }

      /// Gets all components
      using DeviceReader = std::function<void(const json&)>;
      std::unordered_map<std::string_view, DeviceReader> readers;

      auto add_reader = [&]<typename DataT>(const auto& manifest, std::vector<DataT>& instances)
      {
        readers.emplace(manifest.class_name, [&instances](const json& device)
                        { instances.push_back(device.get<DataT>()); });
      };
      visitDeviceData(add_reader, sm);

      for (const auto& device : j.at("devices"))
      {
        const auto& name   = device.at("class").get_ref<const std::string&>();
        const auto  reader = readers.find(name);
        if (reader == readers.end())
        {
          Log::error() << "Invalid device class: \"" << name
                       << "\". Check the list of devices in the input file.\n";
          throw std::runtime_error("JSON parser failed");
        }
        reader->second(device);
      }

      /// Gets hierarchical subsystems, which use this system's bases
      if (j.contains("subsystems"))
      {
        if (!j.at("subsystems").empty() && !j.at("devices").empty())
        {
          Log::error() << "\n\tA system with subsystems may only contain buses and subsystems; "
                       << "move its devices into a subsystem.\n";
          throw std::runtime_error("JSON parser failed");
        }

        for (auto& raw_subsystem : j.at("subsystems"))
        {
          SystemModelData<RealT, IdxT> subsystem;
          subsystem.freq_base = sm.freq_base;
          subsystem.va_base   = sm.va_base;
          subsystem.level     = sm.level + 1;

          if (!raw_subsystem.contains("id") || !raw_subsystem.at("id").is_string()
              || raw_subsystem.at("id").template get<std::string>().empty())
          {
            Log::error() << "\n\tEach subsystem requires a non-empty string \"id\".\n";
            throw std::runtime_error("JSON parser failed");
          }
          raw_subsystem.at("id").get_to(subsystem.id);

          // The level is redundant here; it allows a flat layout later.
          if (!raw_subsystem.contains("level")
              || !raw_subsystem.at("level").is_number_integer()
              || raw_subsystem.at("level").get<long long>() != static_cast<long long>(subsystem.level))
          {
            Log::error() << "\n\tSubsystem \"" << subsystem.id << "\" requires \"level\": "
                         << subsystem.level << " (parent level + 1).\n";
            throw std::runtime_error("JSON parser failed");
          }

          parseSystemContents(raw_subsystem, subsystem);
          sm.subsystems.push_back(std::move(subsystem));
        }
      }
    }

    /// Set the initial values of the devices a state names, keyed by case device id
    template <typename DataT>
    void applyDeviceState(const json& devices, std::vector<DataT>& list)
    {
      using InitialValues = typename DataT::InitialValues;
      using RealT         = typename DataT::RealT;

      for (auto& data : list)
      {
        if (devices.contains(data.disambiguation_string))
        {
          for (const auto& entry : devices.at(data.disambiguation_string).items())
          {
            const auto key = Utilities::enum_cast<InitialValues>(entry.key());
            if (key.has_value())
            {
              if (entry.value().is_boolean())
              {
                data.initial_values[key.value()] = entry.value().template get<bool>();
              }
              else
              {
                data.initial_values[key.value()] = entry.value().template get<RealT>();
              }
            }
          }
        }
      }
    }

    /// Set every bus's initial voltage and supplied device values, with buses
    /// keyed by case bus number and devices by case device id
    template <typename RealT, typename IdxT>
    void applyState(const json& state, SystemModelData<RealT, IdxT>& sm)
    {
      const auto& buses = state.at("buses");
      for (auto& bus : sm.bus)
      {
        const auto& initial                      = buses.at(std::to_string(bus.bus_id));
        bus.initial_values[BusInitialValues::Vr] = initial.at("Vr").template get<RealT>();
        bus.initial_values[BusInitialValues::Vi] = initial.at("Vi").template get<RealT>();
      }

      const auto& devices = state.at("devices");
      visitDeviceData([&](const auto&, auto& instances)
                      { applyDeviceState(devices, instances); },
                      sm);

      for (auto& subsystem : sm.subsystems)
      {
        applyState(state, subsystem);
      }
    }

    /// Class -> case ID (or "*") -> variable names in one model output.
    using MonitorSelection = std::map<std::string, std::map<std::string, std::vector<std::string>>, std::less<>>;

    /**
     * @brief Resolve the selection for one class and enable its getters.
     *
     * An explicit case ID replaces the class default, including an empty list.
     * @param[in] monitors Variable names grouped by class and ID.
     * @param[in] kind Device class.
     * @param[in,out] devices All devices of this class.
     * @param[in] id Returns the bus number or device ID.
     * @param[out] columns Columns selected for this output.
     * @param[in] append Preserve variables requested by earlier outputs.
     * @throws std::invalid_argument For an unknown variable name.
     */
    template <typename data_type, typename id_type>
    void applyMonitors(const MonitorSelection&              monitors,
                       std::string_view                     kind,
                       std::vector<data_type>&              devices,
                       id_type                              id,
                       Model::VariableMonitorBase::Columns& columns,
                       bool                                 append)
    {
      using VariableT = typename data_type::MonitorableVariables;
      if (devices.empty())
      {
        return;
      }

      const auto selection = monitors.find(kind);
      if (selection == monitors.end())
      {
        if (!append)
        {
          for (auto& data : devices)
          {
            data.monitored_variables.clear();
          }
        }
        return;
      }

      const auto& targets         = selection->second;
      const auto  parse_variables = [kind](const std::vector<std::string>& names)
      {
        std::set<VariableT> variables;
        for (const auto& name : names)
        {
          const auto variable = Utilities::enum_cast<VariableT>(name);
          if (!variable)
          {
            throw std::invalid_argument(std::format("Unknown {} monitor '{}'", kind, name));
          }
          variables.insert(*variable);
        }
        return variables;
      };

      const auto wildcard = targets.find("*");
      const auto defaults = wildcard == targets.end() ? std::set<VariableT>{} : parse_variables(wildcard->second);
      for (auto& data : devices)
      {
        const auto& key       = id(data);
        const auto  target    = targets.find(key);
        const auto& variables = target == targets.end() ? defaults : parse_variables(target->second);
        if (!append)
        {
          data.monitored_variables.clear();
        }
        for (auto variable : variables)
        {
          data.monitored_variables.insert(variable);
          columns.emplace(kind, key, Utilities::enum_name(variable));
        }
      }
    }

    /**
     * @brief Resolve one output across the system and its subsystems.
     *
     * @param[in] monitors Variable names grouped by class and ID.
     * @param[in,out] model System data, before partitioning.
     * @param[in] append Add to the union of variables for earlier outputs.
     * @return Columns keyed by case ID, independent of the eventual model order.
     */
    template <typename real_type, typename index_type>
    Model::VariableMonitorBase::Columns applyMonitors(const MonitorSelection&                 monitors,
                                                      SystemModelData<real_type, index_type>& model,
                                                      bool                                    append = false)
    {
      const auto bus_id = [](const auto& bus)
      { return std::to_string(bus.bus_id); };
      const auto device_id = [](const auto& device) -> const std::string&
      { return device.disambiguation_string; };

      Model::VariableMonitorBase::Columns columns;
      applyMonitors(monitors, "Bus", model.bus, bus_id, columns, append);
      visitDeviceData([&](const auto& manifest, auto& devices)
                      { applyMonitors(monitors, manifest.class_name, devices, device_id, columns, append); },
                      model);
      for (auto& subsystem : model.subsystems)
      {
        columns.merge(applyMonitors(monitors, subsystem, append));
      }
      return columns;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
