#pragma once

#include <format>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Model/PhasorDynamics/Bus/BusDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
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

      /// Gets all signal nodes (allows for systems without signals)
      if (j.contains("signals"))
      {
        j.at("signals").get_to(sm.signal);
      }

      // Reserve each device vector once, including when parsing a subsystem.
      const auto&                             devices = j.at("devices");
      std::map<std::string_view, std::size_t> counts;
      for (const auto& device : devices)
      {
        ++counts[device.at("class").get_ref<const std::string&>()];
      }
      visitDeviceData([&](const auto& manifest, auto& instances)
                      {
                        if (const auto it = counts.find(manifest.class_name); it != counts.end())
                        {
                          instances.reserve(instances.size() + it->second);
                        } },
                      sm);

      for (const auto& raw_component : devices)
      {
        const auto& kind = raw_component.at("class").get_ref<const std::string&>();
        if (kind == "Branch")
        {
          typename SystemModelData<RealT, IdxT>::BranchDataT branch;
          raw_component.get_to(branch);
          sm.branch.push_back(std::move(branch));
        }
        else if (kind == "Genrou")
        {
          typename SystemModelData<RealT, IdxT>::GenrouDataT genrou;
          raw_component.get_to(genrou);
          sm.genrou.push_back(std::move(genrou));
        }
        else if (kind == "Gensal")
        {
          typename SystemModelData<RealT, IdxT>::GensalDataT gensal;
          raw_component.get_to(gensal);
          sm.gensal.push_back(std::move(gensal));
        }
        else if (kind == "GenClassical")
        {
          typename SystemModelData<RealT, IdxT>::GenClassicalDataT gen_classical;
          raw_component.get_to(gen_classical);
          sm.genclassical.push_back(std::move(gen_classical));
        }
        else if (kind == "LoadZ")
        {
          typename SystemModelData<RealT, IdxT>::LoadZDataT loadz;
          raw_component.get_to(loadz);
          sm.loadz.push_back(std::move(loadz));
        }
        else if (kind == "LoadZIP")
        {
          typename SystemModelData<RealT, IdxT>::LoadZIPDataT loadzip;
          raw_component.get_to(loadzip);
          sm.loadzip.push_back(std::move(loadzip));
        }
        else if (kind == "Regca")
        {
          typename SystemModelData<RealT, IdxT>::RegcaDataT regca;
          raw_component.get_to(regca);
          sm.regca.push_back(std::move(regca));
        }
        else if (kind == "Reecb")
        {
          typename SystemModelData<RealT, IdxT>::ReecbDataT reecb;
          raw_component.get_to(reecb);
          sm.reecb.push_back(std::move(reecb));
        }
        else if (kind == "Repca")
        {
          typename SystemModelData<RealT, IdxT>::RepcaDataT repca;
          raw_component.get_to(repca);
          sm.repca.push_back(std::move(repca));
        }
        else if (kind == "Tgov1")
        {
          typename SystemModelData<RealT, IdxT>::Tgov1DataT gov;
          raw_component.get_to(gov);
          sm.gov.push_back(std::move(gov));
        }
        else if (kind == "GastPti")
        {
          typename SystemModelData<RealT, IdxT>::GastPtiDataT gastpti;
          raw_component.get_to(gastpti);
          sm.gastpti.push_back(std::move(gastpti));
        }
        else if (kind == "Hygov")
        {
          typename SystemModelData<RealT, IdxT>::HygovDataT hygov;
          raw_component.get_to(hygov);
          sm.hygov.push_back(std::move(hygov));
        }
        else if (kind == "Ieeet1")
        {
          typename SystemModelData<RealT, IdxT>::Ieeet1DataT exciter;
          raw_component.get_to(exciter);
          sm.exciter.push_back(std::move(exciter));
        }
        else if (kind == "Esdc1a")
        {
          typename SystemModelData<RealT, IdxT>::Esdc1aDataT exciter;
          raw_component.get_to(exciter);
          sm.esdc1a.push_back(std::move(exciter));
        }
        else if (kind == "SexsPti")
        {
          typename SystemModelData<RealT, IdxT>::SexsPtiDataT exciter;
          raw_component.get_to(exciter);
          sm.sexspti.push_back(std::move(exciter));
        }
        else if (kind == "Ieeest")
        {
          typename SystemModelData<RealT, IdxT>::IeeestDataT stabilizer;
          raw_component.get_to(stabilizer);
          sm.stabilizer.push_back(std::move(stabilizer));
        }
        else if (kind == "ConstantSignalSource")
        {
          typename SystemModelData<RealT, IdxT>::ConstantSourceT source;
          raw_component.get_to(source);
          sm.constant_source.push_back(std::move(source));
        }
        else if (kind == "FunctionSignalSource")
        {
          typename SystemModelData<RealT, IdxT>::FunctionSourceT source;
          raw_component.get_to(source);
          sm.function_source.push_back(std::move(source));
        }
        else
        {
          Log::error() << "\n\tInvalid device class: \"" << kind << "\". "
                       << "\n\tSee the \"devices\" list in your JSON file."
                       << std::endl;
          throw std::runtime_error("JSON parser failed");
        }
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

    template <typename DataT, typename Id>
    bool applyMonitors(const json& monitors, std::string_view kind, std::vector<DataT>& instances, Id id)
    {
      using Variable         = typename DataT::MonitorableVariables;
      using MonitorSelection = std::map<std::string, std::vector<std::string>>;

      if (instances.empty())
      {
        return false;
      }

      const auto selection = monitors.value(kind, MonitorSelection{});
      auto       parse     = [&](const std::vector<std::string>& names)
      {
        std::set<Variable> variables;
        for (const auto& name : names)
        {
          const auto variable = Utilities::enum_cast<Variable>(name);
          if (!variable)
          {
            throw std::invalid_argument(std::format("Unknown {} monitor '{}'", kind, name));
          }
          variables.insert(*variable);
        }
        return variables;
      };

      const auto wildcard = selection.find("*");
      const auto defaults = wildcard == selection.end() ? std::set<Variable>{} : parse(wildcard->second);
      bool       selected = false;
      for (auto& data : instances)
      {
        const auto target         = selection.find(id(data));
        data.monitored_variables  = target == selection.end() ? defaults : parse(target->second);
        selected                 |= !data.monitored_variables.empty();
      }
      return selected;
    }

    /// Replace the monitored variables across the hierarchy and return whether any are selected.
    template <typename RealT, typename IdxT>
    bool applyMonitors(const json& monitors, SystemModelData<RealT, IdxT>& model)
    {
      const auto bus_id = [](const auto& bus)
      { return std::to_string(bus.bus_id); };
      const auto device_id = [](const auto& device) -> const std::string&
      { return device.disambiguation_string; };

      bool selected = applyMonitors(monitors, "Bus", model.bus, bus_id);
      visitDeviceData([&](const auto& manifest, auto& devices)
                      { selected |= applyMonitors(monitors, manifest.class_name, devices, device_id); },
                      model);
      for (auto& subsystem : model.subsystems)
      {
        selected |= applyMonitors(monitors, subsystem);
      }
      return selected;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
