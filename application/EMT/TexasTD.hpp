/**
 * @file TexasTD.hpp
 * @brief Convert the original TexasTD transmission signals to the shared EMT models.
 */
#pragma once

#include <filesystem>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>

#include <nlohmann/json.hpp>

#include <GridKit/CommonMath.hpp>

namespace GridKit::EMT::TexasTD
{
  using json = nlohmann::json;

  void verify(const std::filesystem::path& path);

  /// Only the transmission devices use signal ports. Resolve producers before readers.
  struct Transmission
  {
    double                      power, frequency;
    std::map<unsigned, double>  volts;
    std::map<std::string, json> devices, states;

    Transmission(double va, double hz)
      : power(va), frequency(hz)
    {
    }

    void bus(const json& record)
    {
      volts.emplace(record.at("number"), 1000 * record.at("params").at("kv").get<double>());
    }

    static void rename(json& object, const std::string& from, const std::string& to)
    {
      if (object.contains(from))
      {
        object[to] = std::move(object.at(from));
        object.erase(from);
      }
    }

    /// The external TexasTD export uses short parameter names and embeds monitors.
    /// Emit only the current EMT case schema. Monitor selection belongs to the solver.
    static void convertRecord(json& record)
    {
      record.erase("mon");
      auto&       params = record.at("params");
      const auto& kind   = record.at("class");
      if (kind == "Bus")
        rename(params, "kv", "base_voltage_kv");
      if (kind == "LineDistributed" || kind == "LineLumped")
        rename(params, "K", "num_conductors");
      if (kind == "Transformer")
        rename(params, "N", "num_cores");
      else if (kind == "Bus" || kind == "LineDistributed" || kind == "LineLumped" || kind == "Switch" || kind == "LoadZ" || kind == "LoadRLC" || kind == "VoltageSource")
        rename(params, "N", "num_phases");
    }

    static void scale(json& state, const std::string& name, double base)
    {
      auto& x = state.at(name).at(0);
      x       = x.get<double>() / base;
    }

    void convert()
    {
      std::map<unsigned, std::string> meter;
      unsigned                        next  = 0;
      const double                    omega = 2 * std::numbers::pi * frequency;
      for (auto& [id, device] : devices)
      {
        auto& ports = device.at("ports");
        for (const auto& [name, value] : ports.items())
        {
          if (!name.starts_with("bus"))
          {
            next = std::max(next, value.get<unsigned>());
          }
        }
        if (device.at("class") != "Pmu")
        {
          continue;
        }
        auto&      state = states.at(id);
        const auto bus   = ports.at("bus").get<unsigned>();
        scale(state, "vrms", volts.at(bus));
        scale(state, "p", power);
        scale(state, "q", power);
        state["freq"] = state.at("omega");
        scale(state, "freq", omega);
        rename(ports, "omega", "freq");
        if (!meter.emplace(ports.at("vrms"), id).second)
        {
          throw std::invalid_argument("Duplicate voltage signal at " + id);
        }
      }

      for (auto& [id, device] : devices)
      {
        const auto kind   = device.at("class").get<std::string>();
        auto&      ports  = device.at("ports");
        auto&      params = device.at("params");
        auto&      state  = states.at(id);
        auto       signal = [&](const std::string& old_name, const std::string& name)
        {
          rename(ports, old_name, name);
          rename(state, old_name, name);
        };

        if (kind == "Pmu")
        {
          continue;
        }
        if (kind == "Machine")
        {
          signal("pm", "pmech");
        }
        if (kind == "Ieeest")
        {
          signal("u", "input");
          signal("vss", "output");
          auto& value = state.at("input").at(0);
          value       = value.get<double>() - 1;
        }
        if (kind == "Repca")
        {
          signal("omega", "freq");
          scale(state, "freq", omega);
          scale(state, "v", params.at("V").get<double>());
          scale(state, "p", power);
          scale(state, "q", power);
          params.erase("V");
        }
        if (state.contains("omega"))
        {
          signal("omega", "speed");
          auto& value = state.at("speed").at(0);
          value       = value.get<double>() - 1;
        }
        if (kind == "Hygov")
        {
          // The export gives the power reference, not the gate. At equilibrium
          // the governor's droop error is zero on the turbine base.
          const double rating = params.at("Trate").get<double>() * 1.e6;
          const double droop  = params.at("Rperm").get<double>();
          const double band   = params.value("db1", 0.0);
          if (!(rating > 0 && droop > 0 && band >= 0))
            throw std::invalid_argument("Invalid TexasTD hydro governor rating, droop or deadband at " + id);
          const double reference = state.at("pref").at(0).get<double>() + state.at("paux").at(0).get<double>();
          const double speed     = state.at("speed").at(0).get<double>();
          state["gate"]          = {(power / rating * reference - Math::deadband1(speed, -band, band)) / droop};
        }
        if (kind == "Ieeet1")
        {
          params["Ispdlim"] = params.at("Ispdlim").get<bool>() ? 1 : 0;
          // The exporter allowed negative Ta. Its Ieeet1 used this floor before evaluating the equations.
          if (params.at("Ta").get<double>() < 0)
          {
            params["Ta"] = 1.e-3;
          }
        }
        if (kind == "LineDistributed")
        {
          auto modes  = std::move(params.at("H"));
          params["H"] = json::array();
          for (auto& mode : modes)
          {
            params["tau"].push_back(mode.at("tau"));
            params["H"].push_back(std::move(mode.at("H")));
          }
        }
        if (kind == "Ggov1")
        {
          signal("p", "pelec");
          scale(state, "pelec", power);
        }
        if (kind == "Reeca")
        {
          scale(state, "p", power);
          scale(state, "q", power);
          signal("p", "pe");
          signal("q", "qgen");
        }
        if (state.contains("vt"))
        {
          scale(state, "vt", params.at("V").get<double>());
          params.erase("V");
          if (kind != "Reeca" && kind != "Regca")
          {
            signal("vt", "ec");
          }
        }
        if (kind == "Esst4b")
        {
          // The shared exciter reads terminal power from the same PMU as its voltage.
          const auto& pmu    = meter.at(ports.at("ec").get<unsigned>());
          auto&       source = devices.at(pmu).at("ports");
          if (ports.at("bus") != source.at("bus") || ports.at("i") != source.at("i"))
          {
            throw std::invalid_argument("Exciter and PMU connections disagree at " + id);
          }
          for (const auto* name : {"p", "q"})
          {
            if (!source.contains(name))
            {
              source[name] = ++next;
            }
            ports[name] = source.at(name);
            state[name] = states.at(pmu).at(name);
          }
          params["mva"] = params.at("S").get<double>() / 1.e6;
          params.erase("S");
          ports.erase("bus");
          ports.erase("i");
          state.erase("i");
        }
      }
    }
  };
} // namespace GridKit::EMT::TexasTD
