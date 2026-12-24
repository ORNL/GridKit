#pragma once

#include <format>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include <magic_enum/magic_enum.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/Bus/BusDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorDataJSONParser.hpp>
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

      const auto& devices = j.at("devices");
      sm.devices.reserve(devices.size());
      for (const auto& device : devices)
      {
        sm.devices.push_back(readDevice<RealT, IdxT>(device));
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

    /// Apply supplied fields to the named devices. Unspecified values are retained.
    template <typename RealT, typename IdxT>
    void applyDeviceState(const json& devices, std::vector<DeviceData<RealT, IdxT>>& list)
    {
      for (auto& data : list)
      {
        const auto it = devices.find(data.disambiguation_string);
        if (it == devices.end())
        {
          continue;
        }
        const auto& manifest = findManifest(data.device_class);
        for (const auto& entry : it->items())
        {
          if (const auto key = fieldIndex(manifest.initial_values, entry.key()))
          {
            auto& value = data.initial_values.at(*key);
            if (entry.value().is_boolean())
            {
              value = entry.value().template get<bool>();
            }
            else
            {
              value = entry.value().template get<RealT>();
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
      applyDeviceState(devices, sm.devices);

      for (auto& subsystem : sm.subsystems)
      {
        applyState(state, subsystem);
      }
    }

    /// A per-ID list replaces the class default. Empty lists turn monitoring off.
    class MonitorSelection
    {
    public:
      MonitorSelection(const json& monitors, std::string_view kind, FieldNames names)
        : kind_(kind),
          names_(names),
          selection_(monitors.value(kind, Selections{}))
      {
        if (const auto it = selection_.find("*"); it != selection_.end())
        {
          defaults_ = indices(it->second);
        }
      }

      std::vector<size_t> forId(const std::string& id) const
      {
        const auto it = selection_.find(id);
        return it == selection_.end() ? defaults_ : indices(it->second);
      }

    private:
      std::vector<size_t> indices(const std::vector<std::string>& names) const
      {
        std::set<size_t> variables;
        for (const auto& name : names)
        {
          const auto index = fieldIndex(names_, name);
          if (!index)
          {
            throw std::invalid_argument(std::format("Unknown {} monitor '{}'", kind_, name));
          }
          variables.insert(*index);
        }
        return {variables.begin(), variables.end()};
      }

      using Selections = std::map<std::string, std::vector<std::string>>;
      std::string_view    kind_;
      FieldNames          names_;
      Selections          selection_;
      std::vector<size_t> defaults_;
    };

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
     * @post Each bus and device monitors only the variables selected for it.
     *
     * @throws std::invalid_argument If a selected variable name is unknown.
     */
    template <typename real_type, typename index_type>
    bool applyMonitors(const json&                             monitors,
                       SystemModelData<real_type, index_type>& model)
    {
      bool selected = false;

      if (!model.bus.empty())
      {
        static constexpr auto  names = magic_enum::enum_names<BusMonitorableVariables>();
        const MonitorSelection selection(monitors, "Bus", names);
        for (auto& bus : model.bus)
        {
          bus.monitored_variables.clear();
          for (auto index : selection.forId(std::to_string(bus.bus_id)))
          {
            bus.monitored_variables.insert(static_cast<BusMonitorableVariables>(index));
          }
          selected |= !bus.monitored_variables.empty();
        }
      }

      std::unordered_map<std::string_view, MonitorSelection> selections;
      for (auto& device : model.devices)
      {
        const auto& manifest        = findManifest(device.device_class);
        const auto  it              = selections.try_emplace(manifest.class_name, monitors, manifest.class_name, manifest.monitors).first;
        device.monitored_variables  = it->second.forId(device.disambiguation_string);
        selected                   |= !device.monitored_variables.empty();
      }
      for (auto& subsystem : model.subsystems)
      {
        selected |= applyMonitors(monitors, subsystem);
      }
      return selected;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
