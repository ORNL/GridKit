/**
 * @file AnalysisUtilities.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Solver file of the EMT transient simulation.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <magic_enum/magic_enum.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/ComponentLibrary.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace EMT
  {
    namespace fs = ::std::filesystem;

    using json = ::nlohmann::json;
    using Log  = ::GridKit::Utilities::Logger;

    struct SolverData
    {
      fs::path                                       system_model_file;
      fs::path                                       state_file;
      double                                         dt_monitor; ///< Zero for no intermediate output
      double                                         tmax;
      double                                         rel_tol;
      double                                         abs_tol;   ///< Zero for the tolerances of the models
      double                                         dt_fixed;  ///< Zero for adaptive steps
      std::size_t                                    max_steps; ///< Steps between outputs
      int                                            max_order;
      bool                                           suppress_algebraic_errors; ///< Leave the algebraic variables out of the error test
      AnalysisManager::Sundials::IdaConsistentICType consistent_ic_type;
      std::vector<json>                              events; ///< Commands, each applied at its `time`
      fs::path                                       output_file;
      ::GridKit::Model::VariableMonitorLayout        output_layout;
      SystemModelData<>                              model_data;
    };

    inline constexpr double DEFAULT_SOLVER_REL_TOL = 1.0e-5;

    /// IDA counts steps in `long`, so no limit
    inline constexpr std::size_t UNLIMITED_STEPS = std::numeric_limits<long>::max();

    inline void from_json(const json& j, SolverData& c)
    {
      using namespace magic_enum;

      j.at("system_model_file").get_to(c.system_model_file);
      j.at("state_file").get_to(c.state_file);
      c.dt_monitor = j.value("dt_monitor", 0.0);
      j.at("tmax").get_to(c.tmax);
      c.rel_tol                   = j.value("rel_tol", DEFAULT_SOLVER_REL_TOL);
      c.abs_tol                   = j.value("abs_tol", 0.0);
      c.dt_fixed                  = j.value("dt_fixed", 0.0);
      c.max_steps                 = j.value("max_steps", UNLIMITED_STEPS);
      c.max_order                 = j.value("max_order", 5);
      c.suppress_algebraic_errors = j.value("suppress_algebraic_errors", true);
      c.consistent_ic_type        = AnalysisManager::Sundials::IdaConsistentICType::YA_YDP;

      c.events = j.value("events", std::vector<json>{});

      const auto time = [](const json& event)
      {
        return event.at("time").get<double>();
      };
      const bool ordered = std::ranges::is_sorted(c.events, {}, time);
      const bool inside  = std::ranges::all_of(c.events, [&](const json& event)
                                              { return time(event) > 0.0 && time(event) < c.tmax; });
      if (!ordered || !inside)
      {
        throw std::invalid_argument("Events must be in chronological order, after the initial time and before tmax");
      }

      c.output_file = j.value("output_file", fs::path{});

      using OutputLayout = ::GridKit::Model::VariableMonitorLayout;
      c.output_layout    = OutputLayout::WIDE;
      if (j.contains("output_layout"))
      {
        const auto layout_str  = j.at("output_layout").get<std::string>();
        const auto layout_wrap = enum_cast<OutputLayout>(layout_str, case_insensitive);
        if (!layout_wrap.has_value())
        {
          throw std::invalid_argument(std::format("Invalid output layout \"{}\"", layout_str));
        }
        c.output_layout = layout_wrap.value();
      }
    }

    /// Apply commands to the running model. Only discontinuities require consistent initial conditions.
    template <typename ScalarT, typename IdxT>
    bool applyEvent(const json& event, SystemModel<ScalarT, IdxT>& system)
    {
      if (event.size() != 2 || !event.contains("time") || !event.at("devices").is_object())
      {
        throw std::invalid_argument("An EMT event needs time and devices");
      }
      bool discontinuity = false;
      for (const auto& [id, entries] : event.at("devices").items())
      {
        if (!entries.is_object() || entries.empty())
        {
          throw std::invalid_argument(std::format("{}: expected input commands", id));
        }
        const auto set = [&](auto& model)
        {
          using ModelT = std::remove_cvref_t<decltype(model)>;
          for (const auto& [name, values] : entries.items())
          {
            if (!values.is_array() || !std::ranges::all_of(values, [](const json& value)
                                                           { return value.is_number() && std::isfinite(value.get<double>()); }))
            {
              throw std::invalid_argument(std::format("{}: '{}' needs numbers", id, name));
            }
            const auto command = values.get<std::vector<ScalarT>>();
            if constexpr (std::same_as<ModelT, Signal<ScalarT, IdxT>>)
            {
              Utilities::enumKey<SignalInternalVariables>(name, "signal", id);
              discontinuity |= system.set(model, command);
            }
            else if constexpr (!std::same_as<typename ModelT::InputsT, Utilities::EmptyEnum>)
            {
              const auto input  = Utilities::enumKey<typename ModelT::InputsT>(name, "input", id);
              discontinuity    |= system.set(model, input, command);
            }
            else
            {
              throw std::invalid_argument(std::format("{}: no inputs to set", id));
            }
          }
        };
        ComponentLibrary<ScalarT, IdxT>::visit(system.device(id), set);
      }
      discontinuity |= system.applyCommands();
      return discontinuity;
    }

    /// The case and state paths are relative to the solver file
    inline SolverData parseSolverData(const fs::path& file_path)
    {
      std::ifstream stream(file_path);
      if (!stream)
      {
        throw std::runtime_error("Could not open file " + file_path.string());
      }
      auto data = json::parse(stream).get<SolverData>();

      const auto loc = file_path.parent_path();
      if (!data.system_model_file.is_absolute())
      {
        data.system_model_file = loc / data.system_model_file;
      }
      data.model_data = parseSystemModelData(data.system_model_file);

      if (!data.state_file.is_absolute())
      {
        data.state_file = loc / data.state_file;
      }
      applyState(data.state_file, data.model_data);

      if (!data.output_file.empty())
      {
        data.model_data.monitor_sink.emplace_back(::GridKit::Model::VariableMonitorFormat::CSV,
                                                  data.output_file.string(),
                                                  ",",
                                                  data.output_layout);
      }
      return data;
    }

    inline void checkCommandLine(int argc, const std::string& appName)
    {
      if (argc < 2)
      {
        Log::error() << "No input file provided\n"
                     << std::format(
                            "\n"
                            "Usage:\n"
                            "       {} <json-input-file>\n"
                            "\n"
                            "Please provide a JSON solver file.\n"
                            "\n",
                            appName);
        exit(1);
      }
    }
  } // namespace EMT
} // namespace GridKit
