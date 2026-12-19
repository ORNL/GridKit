#pragma once

#include <cmath>
#include <format>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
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

      /// Gets all components
      for (auto& raw_component : j.at("devices"))
      {
        auto kind = raw_component.at("class").get<std::string>();
        if (kind == "Branch")
        {
          typename SystemModelData<RealT, IdxT>::BranchDataT branch;
          raw_component.get_to(branch);
          sm.branch.push_back(branch);
        }
        else if (kind == "Genrou")
        {
          typename SystemModelData<RealT, IdxT>::GenrouDataT genrou;
          raw_component.get_to(genrou);
          sm.genrou.push_back(genrou);
        }
        else if (kind == "Gensal")
        {
          typename SystemModelData<RealT, IdxT>::GensalDataT gensal;
          raw_component.get_to(gensal);
          sm.gensal.push_back(gensal);
        }
        else if (kind == "GenClassical")
        {
          typename SystemModelData<RealT, IdxT>::GenClassicalDataT gen_classical;
          raw_component.get_to(gen_classical);
          sm.genclassical.push_back(gen_classical);
        }
        else if (kind == "LoadZ")
        {
          typename SystemModelData<RealT, IdxT>::LoadZDataT loadz;
          raw_component.get_to(loadz);
          sm.loadz.push_back(loadz);
        }
        else if (kind == "LoadZIP")
        {
          typename SystemModelData<RealT, IdxT>::LoadZIPDataT loadzip;
          raw_component.get_to(loadzip);
          sm.loadzip.push_back(loadzip);
        }
        else if (kind == "Pmu")
        {
          typename SystemModelData<RealT, IdxT>::PmuDataT pmu;
          raw_component.get_to(pmu);
          sm.pmu.push_back(pmu);
        }
        else if (kind == "Regca")
        {
          typename SystemModelData<RealT, IdxT>::RegcaDataT regca;
          raw_component.get_to(regca);
          sm.regca.push_back(regca);
        }
        else if (kind == "Regcb")
        {
          typename SystemModelData<RealT, IdxT>::RegcbDataT regcb;
          raw_component.get_to(regcb);
          sm.regcb.push_back(regcb);
        }
        else if (kind == "Reece")
        {
          typename SystemModelData<RealT, IdxT>::ReeceDataT reece;
          raw_component.get_to(reece);
          sm.reece.push_back(reece);
        }
        else if (kind == "Repce")
        {
          typename SystemModelData<RealT, IdxT>::RepceDataT repce;
          raw_component.get_to(repce);
          sm.repce.push_back(repce);
        }
        else if (kind == "Aerodynamics")
        {
          typename SystemModelData<RealT, IdxT>::AerodynamicsDataT aerodynamics;
          raw_component.get_to(aerodynamics);
          sm.aerodynamics.push_back(aerodynamics);
        }
        else if (kind == "Wtgara")
        {
          typename SystemModelData<RealT, IdxT>::WtgaraDataT wtgara;
          raw_component.get_to(wtgara);
          sm.wtgara.push_back(wtgara);
        }
        else if (kind == "Wtgptb")
        {
          typename SystemModelData<RealT, IdxT>::WtgptbDataT wtgptb;
          raw_component.get_to(wtgptb);
          sm.wtgptb.push_back(wtgptb);
        }
        else if (kind == "Wtgta")
        {
          typename SystemModelData<RealT, IdxT>::WtgtaDataT wtgta;
          raw_component.get_to(wtgta);
          sm.wtgta.push_back(wtgta);
        }
        else if (kind == "Wtgtb")
        {
          typename SystemModelData<RealT, IdxT>::WtgtbDataT wtgtb;
          raw_component.get_to(wtgtb);
          sm.wtgtb.push_back(wtgtb);
        }
        else if (kind == "Wtgtrqa")
        {
          typename SystemModelData<RealT, IdxT>::WtgtrqaDataT wtgtrqa;
          raw_component.get_to(wtgtrqa);
          sm.wtgtrqa.push_back(wtgtrqa);
        }
        else if (kind == "Reecb")
        {
          typename SystemModelData<RealT, IdxT>::ReecbDataT reecb;
          raw_component.get_to(reecb);
          sm.reecb.push_back(reecb);
        }
        else if (kind == "Repca")
        {
          typename SystemModelData<RealT, IdxT>::RepcaDataT repca;
          raw_component.get_to(repca);
          sm.repca.push_back(repca);
        }
        else if (kind == "Tgov1")
        {
          typename SystemModelData<RealT, IdxT>::Tgov1DataT gov;
          raw_component.get_to(gov);
          sm.gov.push_back(gov);
        }
        else if (kind == "GastPti")
        {
          typename SystemModelData<RealT, IdxT>::GastPtiDataT gastpti;
          raw_component.get_to(gastpti);
          sm.gastpti.push_back(gastpti);
        }
        else if (kind == "Hygov")
        {
          typename SystemModelData<RealT, IdxT>::HygovDataT hygov;
          raw_component.get_to(hygov);
          sm.hygov.push_back(hygov);
        }
        else if (kind == "Ieeet1")
        {
          typename SystemModelData<RealT, IdxT>::Ieeet1DataT exciter;
          raw_component.get_to(exciter);
          sm.exciter.push_back(exciter);
        }
        else if (kind == "Esdc1a")
        {
          typename SystemModelData<RealT, IdxT>::Esdc1aDataT exciter;
          raw_component.get_to(exciter);
          sm.esdc1a.push_back(exciter);
        }
        else if (kind == "SexsPti")
        {
          typename SystemModelData<RealT, IdxT>::SexsPtiDataT exciter;
          raw_component.get_to(exciter);
          sm.sexspti.push_back(exciter);
        }
        else if (kind == "Ieeest")
        {
          typename SystemModelData<RealT, IdxT>::IeeestDataT stabilizer;
          raw_component.get_to(stabilizer);
          sm.stabilizer.push_back(stabilizer);
        }
        else if (kind == "ConstantSignalSource")
        {
          typename SystemModelData<RealT, IdxT>::ConstantSourceT source;
          raw_component.get_to(source);
          sm.constant_source.push_back(source);
        }
        else if (kind == "FunctionSignalSource")
        {
          typename SystemModelData<RealT, IdxT>::FunctionSourceT source;
          raw_component.get_to(source);
          sm.function_source.push_back(source);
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

    /// Read a complete device boundary and check both ends of every signal.
    template <typename DataT>
    void applyDeviceState(const json& devices, std::vector<DataT>& list, std::map<typename DataT::IdxT, typename DataT::RealT>& signals)
    {
      using InitialValue = typename DataT::InitialValues;
      using RealT        = typename DataT::RealT;
      for (auto& data : list)
      {
        const auto& values = devices.at(data.disambiguation_string);
        data.initial_values.clear();
        for (const auto& entry : values.items())
        {
          const auto key = Utilities::enum_cast<InitialValue>(entry.key());
          if (!key)
          {
            throw std::invalid_argument(data.label() + ": unknown initial value " + entry.key());
          }
          if (entry.value().is_boolean())
          {
            data.initial_values[*key] = entry.value().template get<bool>();
          }
          else
          {
            data.initial_values[*key] = entry.value().template get<RealT>();
          }
        }

        const Model::InitialValueReader reader(data, data.disambiguation_string.c_str());
        if (!data.active())
        {
          continue;
        }
        for (const auto key : Utilities::enum_values<InitialValue>())
        {
          if constexpr (std::is_same_v<InitialValue, Controller::RepceInitialValues>)
          {
            // REPCE has a variable number of unit and shunt ports.
            if (!Controller::requiredValue(data, key))
            {
              if (data.initial_values.contains(key))
                throw std::invalid_argument(data.label() + ": unexpected " + std::string(Utilities::enum_name(key)));
              continue;
            }
          }
          const auto name = Utilities::enum_name(key);
          if (name != "in_service" && name != "tap" && name != "phase")
          {
            (void) reader.requireReal(key);
          }
        }

        const auto check = [&](const auto& ports)
        {
          for (const auto& [port, id] : ports)
          {
            const auto  name          = Utilities::enum_name(port);
            const auto  key           = Utilities::enum_cast<InitialValue>(name).value();
            const RealT value         = reader.requireReal(key);
            const auto [it, inserted] = signals.emplace(id, value);
            if (!inserted && std::abs(it->second - value) > INITIAL_STATE_TOLERANCE<RealT>)
            {
              throw std::invalid_argument(std::format("{}: {} disagrees with signal {}", data.label(), name, id));
            }
          }
        };
        check(data.signal_inputs);
        check(data.signal_outputs);
      }
    }

    /// Set every bus's initial voltage and supplied device values, with buses
    /// keyed by case bus number and devices by case device id
    template <typename RealT, typename IdxT>
    void applyState(const json& state, SystemModelData<RealT, IdxT>& sm)
    {
      std::map<IdxT, RealT> signals;
      const auto&           buses = state.at("buses");
      for (auto& bus : sm.bus)
      {
        const auto& initial = buses.at(std::to_string(bus.bus_id));
        for (const auto key : {BusInitialValues::Vr, BusInitialValues::Vi})
        {
          const auto  name  = Utilities::enum_name(key);
          const auto& value = initial.at(std::string(name));
          if (!value.is_number() || !std::isfinite(value.template get<RealT>()))
          {
            throw std::invalid_argument(std::format("Bus {}: {} must be finite and numeric", bus.bus_id, name));
          }
          bus.initial_values[key] = value.template get<RealT>();
        }
      }

      const auto& devices = state.at("devices");
      applyDeviceState(devices, sm.branch, signals);
      applyDeviceState(devices, sm.regca, signals);
      applyDeviceState(devices, sm.regcb, signals);
      applyDeviceState(devices, sm.reece, signals);
      applyDeviceState(devices, sm.repce, signals);
      applyDeviceState(devices, sm.aerodynamics, signals);
      applyDeviceState(devices, sm.wtgara, signals);
      applyDeviceState(devices, sm.wtgptb, signals);
      applyDeviceState(devices, sm.wtgta, signals);
      applyDeviceState(devices, sm.wtgtb, signals);
      applyDeviceState(devices, sm.wtgtrqa, signals);
      applyDeviceState(devices, sm.reecb, signals);
      applyDeviceState(devices, sm.repca, signals);
      applyDeviceState(devices, sm.genrou, signals);
      applyDeviceState(devices, sm.gensal, signals);
      applyDeviceState(devices, sm.genclassical, signals);
      applyDeviceState(devices, sm.loadz, signals);
      applyDeviceState(devices, sm.loadzip, signals);
      applyDeviceState(devices, sm.pmu, signals);
      applyDeviceState(devices, sm.gov, signals);
      applyDeviceState(devices, sm.esdc1a, signals);
      applyDeviceState(devices, sm.gastpti, signals);
      applyDeviceState(devices, sm.hygov, signals);
      applyDeviceState(devices, sm.exciter, signals);
      applyDeviceState(devices, sm.sexspti, signals);
      applyDeviceState(devices, sm.stabilizer, signals);
      applyDeviceState(devices, sm.constant_source, signals);
      applyDeviceState(devices, sm.function_source, signals);

      for (auto& subsystem : sm.subsystems)
      {
        applyState(state, subsystem);
      }
      sm.has_state = true;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
