/**
 * @file AnalysisUtilities.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Solver file of the EMT transient simulation.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include <magic_enum/magic_enum.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Testing/AggregateErrors.hpp>
#include <GridKit/Testing/CSV.hpp>
#include <GridKit/Testing/Tokenizer.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace EMT
  {
    namespace fs = ::std::filesystem;

    using json = ::nlohmann::json;
    using Log  = ::GridKit::Utilities::Logger;

    struct Event
    {
      double                                                time;
      std::vector<SystemModel<double, size_t>::InputChange> changes;
    };

    struct OpeningWindow
    {
      double earliest;
      double latest;
    };

    using OpeningKey = std::pair<std::string, size_t>; // Device ID and one-based phase

    struct SolverData
    {
      ::GridKit::Model::VariableMonitorFormat        output_format;
      fs::path                                       partition_file;
      bool                                           block_klu{false};
      bool                                           trace_steps{false};
      fs::path                                       partition_costs;
      std::vector<size_t>                            interface_buses;
      fs::path                                       system_model_file;
      fs::path                                       state_file;
      double                                         dt_monitor; ///< Zero for no intermediate output
      double                                         tmax;
      double                                         rel_tol;
      double                                         abs_tol;   ///< Zero for the tolerances of the models
      double                                         dt_fixed;  ///< Zero for adaptive steps
      std::size_t                                    max_steps; ///< Steps between outputs
      int                                            max_order;
      std::optional<double>                          event_ic_tol;              ///< Weighted correction target at commanded discontinuities
      std::optional<bool>                            suppress_algebraic_errors; ///< Leave the algebraic variables out of the error test
      AnalysisManager::Sundials::IdaConsistentICType consistent_ic_type;
      std::vector<Event>                             events; ///< Signal inputs, each set at its `time`
      fs::path                                       output_file;
      fs::path                                       reference_file; ///< Empty for no comparison
      double                                         error_tol;      ///< Bound on the total relative error against the reference
      ::GridKit::Model::VariableMonitorLayout        output_layout;
      MonitorSelection                               monitors;
      std::map<std::string, std::string>             event_labels;
      std::map<OpeningKey, OpeningWindow>            expected_openings;
    };

    inline constexpr double DEFAULT_SOLVER_REL_TOL   = 1.0e-2;
    inline constexpr int    DEFAULT_SOLVER_MAX_ORDER = 2;
    inline constexpr double DEFAULT_VERIFICATION_TOL = 1.0e-4;

    /// Largest difference between a reference time and the time of the monitor row it is compared with
    inline constexpr double REFERENCE_TIME_TOL = 1.0e-9;

    /// IDA counts steps in `long`, so no limit
    inline constexpr std::size_t UNLIMITED_STEPS = std::numeric_limits<long>::max();

    inline void from_json(const json& j, SolverData& c)
    {
      using namespace magic_enum;

      if (j.contains("partition_file"))
      {
        j.at("partition_file").get_to(c.partition_file);
        if (c.partition_file.empty() || j.contains("system_model_file") || j.contains("state_file"))
        {
          throw std::invalid_argument("Use a partition file or a case and state pair");
        }
      }
      else
      {
        j.at("system_model_file").get_to(c.system_model_file);
        j.at("state_file").get_to(c.state_file);
      }
      c.interface_buses = j.value("interface_buses", std::vector<size_t>{});
      c.partition_costs = j.value("partition_costs", fs::path{});
      c.block_klu       = j.value("block_klu", false) || !c.interface_buses.empty() || !c.partition_costs.empty();
      c.dt_monitor      = j.value("dt_monitor", 0.0);
      j.at("tmax").get_to(c.tmax);
      c.rel_tol            = j.value("rel_tol", DEFAULT_SOLVER_REL_TOL);
      c.abs_tol            = j.value("abs_tol", 0.0);
      c.dt_fixed           = j.value("dt_fixed", 0.0);
      c.trace_steps        = j.value("trace_steps", false);
      c.max_steps          = j.value("max_steps", UNLIMITED_STEPS);
      c.max_order          = j.value("max_order", DEFAULT_SOLVER_MAX_ORDER);
      c.consistent_ic_type = AnalysisManager::Sundials::IdaConsistentICType::YA_YDP;
      if (j.contains("suppress_algebraic_errors"))
      {
        c.suppress_algebraic_errors = j.at("suppress_algebraic_errors").get<bool>();
      }

      if (j.contains("event_ic_tol"))
      {
        const auto tol = j.at("event_ic_tol").get<double>();
        if (!std::isfinite(tol) || tol <= 0.0)
        {
          throw std::invalid_argument("event_ic_tol must be positive and finite");
        }
        c.event_ic_tol = tol;
      }
      c.output_file    = j.value("output_file", fs::path{});
      c.reference_file = j.value("reference_file", fs::path{});
      c.error_tol      = j.value("error_tolerance", DEFAULT_VERIFICATION_TOL);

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
      using Format      = ::GridKit::Model::VariableMonitorFormat;
      const auto format = j.value("output_format", std::string{"csv"});
      if (format != "csv" && format != "binary")
        throw std::invalid_argument("EMT output_format must be csv or binary");
      c.output_format = format == "binary" ? Format::BINARY : Format::CSV;
      if (c.output_format == Format::BINARY && c.output_layout != OutputLayout::WIDE)
        throw std::invalid_argument("Binary monitors require wide output");
      if (!c.reference_file.empty() && (c.output_file.empty() || c.output_layout != OutputLayout::WIDE || c.output_format != Format::CSV))
      {
        throw std::invalid_argument("Reference comparison requires a wide CSV output file");
      }
    }

    /// Resolve case IDs once and group simultaneous events in file order.
    inline std::vector<Event> parseEvents(const json& events, SolverData& data)
    {
      if (!events.is_array())
      {
        throw std::invalid_argument("Expected an array of events");
      }
      std::vector<Event> result;
      for (const auto& event : events)
      {
        const auto time = event.at("time").get<double>();
        if (!(time > 0.0 && time < data.tmax) || (!result.empty() && time < result.back().time))
        {
          throw std::invalid_argument("Events must be in chronological order, after the initial time and before tmax");
        }
        if (result.empty() || time != result.back().time)
        {
          result.push_back({time, {}});
        }
        const auto& devices = event.at("devices");
        if (!devices.is_object())
        {
          throw std::invalid_argument("Expected device IDs in the event");
        }
        for (const auto& [id, inputs] : devices.items())
        {
          data.event_labels.try_emplace(id);
          if (!inputs.is_object())
          {
            throw std::invalid_argument(std::format("Invalid event for device '{}'", id));
          }
          for (const auto& [input, values] : inputs.items())
          {
            result.back().changes.push_back({id, input, values.get<std::vector<double>>()});
          }
        }
      }
      return result;
    }

    /// The case, state and reference paths are relative to the solver file
    inline SolverData parseSolverData(const fs::path& file_path)
    {
      std::ifstream stream(file_path);
      if (!stream)
      {
        throw std::runtime_error("Could not open file " + file_path.string());
      }
      const auto solver = json::parse(stream);
      auto       data   = solver.get<SolverData>();

      const auto loc = file_path.parent_path();
      if (!data.partition_file.empty() && !data.partition_file.is_absolute())
      {
        data.partition_file = loc / data.partition_file;
      }
      if (!data.system_model_file.empty() && !data.system_model_file.is_absolute())
      {
        data.system_model_file = loc / data.system_model_file;
      }

      if (!data.state_file.empty() && !data.state_file.is_absolute())
      {
        data.state_file = loc / data.state_file;
      }

      if (!data.reference_file.empty() && !data.reference_file.is_absolute())
      {
        data.reference_file = loc / data.reference_file;
      }

      data.monitors = solver.value("monitors", MonitorSelection{});
      if (solver.contains("events"))
      {
        data.events = parseEvents(solver.at("events"), data);
      }
      if (solver.contains("expected_openings"))
      {
        const auto& expected = solver.at("expected_openings");
        if (!expected.is_array() || expected.empty())
          throw std::invalid_argument("Expected a nonempty array of switch openings");
        for (const auto& item : expected)
        {
          const auto          id    = item.at("device").get<std::string>();
          const auto&         phase = item.at("phase");
          const OpeningWindow window{item.at("earliest").get<double>(), item.at("latest").get<double>()};
          if (!data.event_labels.contains(id) || !phase.is_number_unsigned() || phase == 0
              || !(0 <= window.earliest && window.earliest <= window.latest && window.latest <= data.tmax))
            throw std::invalid_argument("Invalid expected opening for " + id);
          if (!data.expected_openings.emplace(OpeningKey{id, phase.get<size_t>()}, window).second)
            throw std::invalid_argument("Repeated expected opening for " + id);
        }
      }
      return data;
    }

    /// Each event device has exactly one owner. Check its physical openings, not the commands.
    inline bool checkOpenings(const SolverData& data, SystemModel<double, size_t>& system)
    {
      if (data.expected_openings.empty())
        return true;
      std::map<OpeningKey, OpeningWindow> pending;
      for (const auto& [key, window] : data.expected_openings)
      {
        const auto& label = data.event_labels.at(key.first);
        if (!label.empty())
          pending.emplace(OpeningKey{label, key.second}, window);
      }
      for (const auto& opening : system.openings())
      {
        auto match = pending.find({opening.label, opening.phase});
        if (match == pending.end() || !(match->second.earliest <= opening.time && opening.time <= match->second.latest))
        {
          Log::error() << std::format("Unexpected opening of {} phase {} at {:.17g} s\n", opening.label, opening.phase, opening.time);
          return false;
        }
        pending.erase(match);
      }
      if (!pending.empty() || system.sizeRoots() != 0)
      {
        Log::error() << "Missing or pending switch opening at the final time\n";
        return false;
      }
      return true;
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

    /**
     * @brief Compare the monitor output with the reference file.
     *
     * The reference has monitored columns, found by name, at monitor times.
     * It is compared with the first monitor row at each of its times, since an
     * event, a current zero or an arriving jump adds rows at its own time.
     *
     * @param[in] solver_data Solver data with a wide CSV output file.
     * @return Whether the total relative error is below the tolerance, or a
     *         pass without a reference.
     *
     * @throws std::runtime_error if a reference column or time is not in the output.
     */
    inline Testing::TestStatus checkErrors(const SolverData& solver_data)
    {
      auto status = Testing::TestStatus{"monitor file vs reference file"};
      if (solver_data.reference_file.empty())
      {
        return status;
      }

      auto output    = Testing::checkOpenFile(solver_data.output_file.string());
      auto reference = Testing::checkOpenFile(solver_data.reference_file.string());

      std::string line;
      std::getline(output, line);
      const auto monitored = Testing::Tokenizer<>(line, ',')();
      std::getline(reference, line);
      const auto labels = Testing::Tokenizer<>(line, ',')();

      // Column of the monitor output for each reference column, the time first
      std::vector<std::size_t> columns{0};
      for (const auto& label : std::span{labels}.subspan(1))
      {
        const auto found = std::ranges::find(monitored, label);
        if (found == monitored.end())
        {
          throw std::runtime_error(std::format("Reference column {} is not monitored", label));
        }
        columns.push_back(static_cast<std::size_t>(found - monitored.begin()));
      }

      auto errors = Testing::makeErrorSet(Testing::ErrorType::RELATIVE, std::span{labels}.subspan(1));
      while (std::getline(reference, line))
      {
        const Testing::OutputAtTime expected(Testing::Tokenizer<double>(line, ',')());

        std::vector<double> row;
        do
        {
          if (!std::getline(output, line))
          {
            throw std::runtime_error(std::format("No monitor output at reference time {}", expected.t));
          }
          row = Testing::Tokenizer<double>(line, ',')();
        } while (row.front() < expected.t - REFERENCE_TIME_TOL);
        if (row.front() > expected.t + REFERENCE_TIME_TOL)
        {
          throw std::runtime_error(std::format("No monitor output at reference time {}", expected.t));
        }

        std::vector<double> values;
        for (const auto column : columns)
        {
          values.push_back(row[column]);
        }
        errors->push(Testing::OutputAtTime(values), expected);
      }
      errors->wrap();
      errors->display();

      status *= errors->total_error.max_value < solver_data.error_tol;
      status.report();
      return status;
    }
  } // namespace EMT
} // namespace GridKit
