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
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using json          = nlohmann::json;
    using Log           = ::GridKit::Utilities::Logger;
    using MonitorFormat = ::GridKit::Model::VariableMonitorFormat;

    template <typename RealT, typename IdxT>
    void parseSystemContents(const json& j, SystemModelData<RealT, IdxT>& sm);

    /// JSON parser function implementation for the `SystemModelData` type
    ///
    /// See the `README.md` in `GridKit/Model/PhasorDynamics` for more information
    template <typename RealT = double, typename IdxT = size_t>
    void from_json(const json& j, SystemModelData<RealT, IdxT>& sm)
    {
      auto enum_parse = []<typename EnumT, typename KeyT>(EnumT, KeyT&& key)
      {
        return magic_enum::enum_cast<EnumT>(key, magic_enum::case_insensitive);
      };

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

      // TODO: REMOVE. Case files should not configure output; the solver file
      // sets it with `output_file` and `output_layout`.
      if (j.contains("monitors"))
      {
        for (auto&& raw_mon : j.at("monitors"))
        {
          auto file_name = raw_mon.value("file_name", std::string{});
          auto fmt_str   = raw_mon.at("format").get<std::string>();
          auto format    = enum_parse(MonitorFormat{}, fmt_str);
          auto delim     = raw_mon.value("delim", std::string(","));
          if (format.has_value())
          {
            sm.monitor_sink.emplace_back(format.value(), file_name, delim);
          }
          else
          {
            Log::error() << "\n\tInvalid monitor format: \"" << fmt_str << "\"."
                         << "\n\tSee the \"monitors\" list in your JSON file."
                         << std::endl;
          }
        }
      }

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

    /**
     * @brief Select variables to monitor for one component class.
     *
     * A bus or device with its own list uses it in place of the class
     * default (`"*"`). An empty list turns off monitoring for that component.
     *
     * @tparam data_type Bus or device data type.
     * @tparam id_type Type of the function that identifies a component.
     *
     * @param[in] monitors The solver file's `monitors` object.
     * @param[in] kind Class name in `monitors`.
     * @param[in,out] devices Buses or devices of this class.
     * @param[in] id Returns the bus number or device ID as a string.
     *
     * @return `true` if any component in `devices` has a variable to monitor.
     *
     * @pre All entries in `devices` belong to the class named by `kind`.
     * @post Unmatched components have no monitored variables.
     *
     * @throws std::invalid_argument If a selected variable name is unknown.
     */
    template <typename data_type, typename id_type>
    bool applyMonitors(const json&             monitors,
                       std::string_view        kind,
                       std::vector<data_type>& devices,
                       id_type                 id)
    {
      using VariableT         = typename data_type::MonitorableVariables;
      using MonitorSelectionT = std::map<std::string, std::vector<std::string>>;

      if (devices.empty())
      {
        return false;
      }

      const auto selection = monitors.value(kind, MonitorSelectionT{});

      /**
       * Match names to the variables this class can monitor. Reject unknown
       * names and count repeated names only once.
       */
      const auto parse_variables = [kind](const std::vector<std::string>& names)
      {
        std::set<VariableT> variables;
        for (const auto& name : names)
        {
          const auto variable = Utilities::enum_cast<VariableT>(name);
          if (!variable)
          {
            throw std::invalid_argument(
                std::format("Unknown {} monitor '{}'", kind, name));
          }
          variables.insert(*variable);
        }
        return variables;
      };

      const auto wildcard = selection.find("*");
      const auto defaults = wildcard == selection.end()
                                ? std::set<VariableT>{}
                                : parse_variables(wildcard->second);
      bool       selected = false;
      for (auto& data : devices)
      {
        const auto target         = selection.find(id(data));
        data.monitored_variables  = target == selection.end()
                                        ? defaults
                                        : parse_variables(target->second);
        selected                 |= !data.monitored_variables.empty();
      }
      return selected;
    }

    /**
     * @brief Apply solver monitor selections to a system and its subsystems.
     *
     * Buses use their case bus numbers. Devices use their class names and IDs.
     *
     * @tparam real_type Real parameter type.
     * @tparam index_type Integer index type.
     *
     * @param[in] monitors The solver file's `monitors` object.
     * @param[in,out] model Data for the system and its subsystems.
     *
     * @return `true` if the system or any subsystem has a variable to monitor.
     *
     * @pre The case file has been read into `model`.
     * @post The solver selections replace all case file `mon` selections.
     *
     * @throws std::invalid_argument If a selected variable name is unknown.
     */
    template <typename real_type, typename index_type>
    bool applyMonitors(const json&                             monitors,
                       SystemModelData<real_type, index_type>& model)
    {
      const auto bus_id = [](const auto& bus)
      { return std::to_string(bus.bus_id); };
      const auto device_id = [](const auto& device) -> const std::string&
      { return device.disambiguation_string; };

      bool selected = applyMonitors(monitors, "Bus", model.bus, bus_id);

      /**
       * Apply each class's selection to its devices. Use `|=` so every
       * class and subsystem is processed even after the first match.
       */
      visitDeviceData([&](const auto& manifest, auto& devices)
                      { selected |= applyMonitors(monitors,
                                                  manifest.class_name,
                                                  devices,
                                                  device_id); },
                      model);
      for (auto& subsystem : model.subsystems)
      {
        selected |= applyMonitors(monitors, subsystem);
      }
      return selected;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
