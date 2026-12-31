#pragma once

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <variant>
#include <vector>

#include <magic_enum/magic_enum.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelDataJSONParser.hpp>
#include <GridKit/Model/VariableMonitor.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Solver/Dynamic/SolverMonitor.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace fs = ::std::filesystem;

    using AnalysisManager::SolverSelection;
    using MonitorColumns = Model::VariableMonitorBase::Columns;

    /**
     * @brief Describes an event that is used to modify the simulation at the
     * given time point
     *
     * ContingencyAnalysis repeats fault events at each bus with the same R and X.
     */
    struct SystemEvent
    {
      /// Type of event determines action performed
      enum class Type
      {
        FAULT_ON,
        FAULT_OFF,
        IN_SERVICE,
        OUT_OF_SERVICE
      };

      /// Time event takes place
      double      time;
      /// Event type
      Type        type;
      /// Faulted bus
      std::size_t bus;
      /// Fault resistance [p.u.]
      double      R{0.0};
      /// Fault reactance [p.u.]
      double      X{0.0};
      /// Case-file `id` of the branch to put in or out of service
      std::string device;
    };

    struct ReferenceComparison
    {
      fs::path            file;
      std::vector<double> tolerance;
      Testing::ErrorType  error_type;
      double              abs_err_threshold;
    };

    /// Each study output has one producer and an optional reference comparison.
    struct StudyOutput
    {
      Model::VariableMonitorBase::SinkSpec          sink;
      std::variant<MonitorColumns, SolverSelection> monitors;
      std::optional<ReferenceComparison>            reference;
    };

    /**
     * @brief Data defined in JSON file for parameterized study
     */
    struct StudyData
    {
      /// path to system model JSON file
      fs::path                                       system_model_file;
      /// path to state JSON file with the initial operating point
      fs::path                                       state_file;
      /// optional path to partition JSON file, not used by ContingencyAnalysis
      fs::path                                       partition_file;
      /// monitor output time step size, or 0 for no intermediate monitoring
      double                                         dt_monitor;
      /// max time
      double                                         tmax;
      /// relative tolerance for the solver
      double                                         rel_tol;
      /// absolute tolerance for the solver
      double                                         abs_tol;
      /// fixed solver time step size, or 0 for adaptive stepping
      double                                         dt_fixed;
      /// maximum number of solver time steps, or 0 for the IDA default
      std::size_t                                    max_steps;
      /// maximum IDA integration method order
      int                                            max_order;
      /// IDA consistent initial condition calculation type
      AnalysisManager::Sundials::IdaConsistentICType consistent_ic_type;
      /// set of system events
      std::vector<SystemEvent>                       events;
      /// Each file has an independent selection and format.
      std::vector<StudyOutput>                       outputs;
      /// Instance of model data
      SystemModelData<>                              model_data;

      bool hasReference() const
      {
        return std::ranges::any_of(outputs, [](const auto& output)
                                   { return output.reference.has_value(); });
      }
    };

    using json = ::nlohmann::json;
    using Log  = ::GridKit::Utilities::Logger;

    inline constexpr double DEFAULT_SOLVER_REL_TOL   = 1.0e-7;
    inline constexpr double DEFAULT_SOLVER_ABS_TOL   = 1.0e-9;
    inline constexpr double DEFAULT_VERIFICATION_TOL = 1.0e-4;

    /// Read a named output option and identify invalid settings in the study.
    template <typename enum_type>
    auto outputOption(const json& item, const char* key, enum_type fallback)
    {
      if (!item.contains(key))
      {
        return fallback;
      }
      const auto name   = item.at(key).get<std::string>();
      const auto option = magic_enum::enum_cast<enum_type>(name, magic_enum::case_insensitive);
      if (!option)
      {
        throw std::invalid_argument(std::format("Invalid {} '{}'", key, name));
      }
      return *option;
    }

    /// Resolve model selections against the case before partitioning.
    std::optional<StudyOutput> parseStudyOutput(const json& j, SystemModelData<>& model)
    {
      using Sampling = SolverSelection::Sampling;
      using Format   = Model::VariableMonitorFormat;
      using Layout   = Model::VariableMonitorLayout;
      enum class Source
      {
        MODEL,
        SOLVER
      };

      StudyOutput output;
      const auto& monitors = j.at("monitors");
      bool        selected;
      if (outputOption(j, "source", Source::MODEL) == Source::SOLVER)
      {
        auto& selection = output.monitors.emplace<SolverSelection>();
        monitors.get_to(selection.variables);
        selection.sampling = outputOption(j, "sampling", Sampling::OUTPUT);
        selected           = !selection.variables.empty();
      }
      else
      {
        if (j.contains("sampling"))
        {
          throw std::invalid_argument("sampling requires a solver output");
        }
        auto& columns = std::get<MonitorColumns>(output.monitors);
        columns       = applyMonitors(monitors.get<MonitorSelection>(), model, true);
        selected      = !columns.empty();
      }

      auto& sink = output.sink;
      j.at("output_file").get_to(sink.file_name);
      if (sink.file_name.empty() || sink.file_name.find('\0') != std::string::npos)
      {
        throw std::invalid_argument("Invalid output file");
      }
      sink.format = outputOption(j, "output_format", Format::CSV);
      sink.layout = outputOption(j, "output_layout", Layout::WIDE);
      sink.delim  = j.value("output_delim", ",");

      if (!selected)
      {
        if (j.contains("reference_file"))
        {
          throw std::invalid_argument("reference_file requires a nonempty monitor selection");
        }
        return std::nullopt;
      }
      if (!j.contains("reference_file"))
      {
        return output;
      }
      if (sink.layout != Layout::WIDE || sink.format != Format::CSV || sink.delim != ",")
      {
        throw std::invalid_argument("reference_file requires wide, comma-delimited CSV output");
      }
      auto& reference = output.reference.emplace();
      j.at("reference_file").get_to(reference.file);
      if (reference.file.empty())
      {
        throw std::invalid_argument("reference_file must not be empty");
      }
      reference.error_type        = outputOption(j, "error_type", Testing::ErrorType::RELATIVE);
      reference.abs_err_threshold = j.value("abs_err_threshold", Testing::DEFAULT_ABS_ERROR_THRESHOLD);
      if (j.contains("error_tolerance") && j.at("error_tolerance").is_array())
      {
        j.at("error_tolerance").get_to(reference.tolerance);
        if (reference.tolerance.empty())
        {
          throw std::invalid_argument("error_tolerance must not be empty");
        }
      }
      else
      {
        reference.tolerance = {j.value("error_tolerance", DEFAULT_VERIFICATION_TOL)};
      }
      return output;
    }

    /**
     * @brief JSON parser implementation for `StudyData`
     */
    void from_json(const json& j, StudyData& c)
    {
      using namespace magic_enum;

      j.at("system_model_file").get_to(c.system_model_file);
      if (j.contains("state_file"))
      {
        j.at("state_file").get_to(c.state_file);
      }
      if (j.contains("partition_file"))
      {
        j.at("partition_file").get_to(c.partition_file);
      }
      c.dt_monitor = j.value("dt_monitor", 0.0);
      j.at("tmax").get_to(c.tmax);
      c.rel_tol            = j.value("rel_tol", DEFAULT_SOLVER_REL_TOL);
      c.abs_tol            = j.value("abs_tol", DEFAULT_SOLVER_ABS_TOL);
      c.dt_fixed           = j.value("dt_fixed", 0.0);
      c.max_steps          = j.value("max_steps", std::size_t{0});
      c.max_order          = j.value("max_order", 5);
      c.consistent_ic_type = AnalysisManager::Sundials::IdaConsistentICType::YA_YDP;
      if (j.contains("consistent_ic_type"))
      {
        const auto consistent_ic_type_str = j.at("consistent_ic_type").get<std::string>();
        if (consistent_ic_type_str == "y")
        {
          c.consistent_ic_type = AnalysisManager::Sundials::IdaConsistentICType::Y;
        }
        else if (consistent_ic_type_str == "ya_ydp")
        {
          c.consistent_ic_type = AnalysisManager::Sundials::IdaConsistentICType::YA_YDP;
        }
        else
        {
          Log::error() << "Invalid IDA consistent initial condition type \""
                       << consistent_ic_type_str << "\"; "
                       << "must be either \"y\" or \"ya_ydp\"";
        }
      }

      for (auto& raw_event : j.at("events"))
      {
        auto& event = c.events.emplace_back();
        raw_event.at("time").get_to(event.time);
        event.bus    = raw_event.value("bus", INVALID_INDEX<std::size_t>);
        event.device = raw_event.value("device", std::string{});

        auto type_str   = raw_event.at("type").get<std::string>();
        using EventType = SystemEvent::Type;
        auto type_wrap  = enum_cast<EventType>(type_str, case_insensitive);
        if (!type_wrap.has_value())
        {
          Log::error() << "Unable to parse event type \"" << type_str << "\"\n";
        }
        event.type = type_wrap.value();
        if (event.type == EventType::FAULT_ON)
        {
          raw_event.at("R").get_to(event.R);
          raw_event.at("X").get_to(event.X);
        }
      }
    }

    /// Register this producer's outputs before allocation or configuration.
    template <typename producer_type>
    void addMonitorSinks(const StudyData& study, producer_type& producer)
    {
      using SelectionT = typename producer_type::MonitorSpec::SelectionT;

      for (const auto& output : study.outputs)
      {
        const auto* monitors = std::get_if<SelectionT>(&output.monitors);
        if (!monitors)
        {
          continue;
        }
        if (producer.addMonitorSink({output.sink, *monitors}) != 0)
        {
          throw std::runtime_error("Failed to add monitor sink " + output.sink.file_name);
        }
      }
    }

    /**
     * @brief Check for existence and successful input file open
     */
    std::ifstream openFile(const fs::path& file_path)
    {
      if (!exists(file_path))
      {
        Log::error() << "File not found: " << file_path << std::endl;
      }
      auto fs = std::ifstream(file_path);
      if (!fs)
      {
        Log::error() << "Failed to open file: " << file_path << std::endl;
      }
      return fs;
    }

    /**
     * @brief Wrapper function to configure @ref StudyData from JSON.
     *
     * @param[in] file_path Path of the file containing the provided JSON data.
     * @param[in] input Parsed JSON data.
     *
     * @return Configured @ref StudyData object.
     */
    StudyData parseStudyData(const fs::path& file_path, const json& input)
    {
      auto data = StudyData(input);

      auto loc = file_path.parent_path();
      if (!data.system_model_file.is_absolute())
      {
        data.system_model_file = loc / data.system_model_file;
      }
      if (!data.state_file.empty())
      {
        if (!data.state_file.is_absolute())
        {
          data.state_file = loc / data.state_file;
        }
      }
      if (!data.partition_file.empty())
      {
        if (!data.partition_file.is_absolute())
        {
          data.partition_file = loc / data.partition_file;
        }
      }

      data.model_data = parseSystemModelData(data.system_model_file);
      if (!data.state_file.empty())
      {
        applyState(data.state_file, data.model_data);
      }
      else
      {
        Log::summary() << "No state_file supplied. Using model defaults for initialization "
                          "(bus voltage Vr=1, Vi=0 and branch tap=1, phase=0).\n";
      }

      std::vector<fs::path> used       = {file_path, data.system_model_file, data.state_file, data.partition_file};
      const auto            add_output = [&](const json& item)
      {
        auto output = parseStudyOutput(item, data.model_data);
        if (!output)
        {
          return;
        }
        auto& file = output->sink.file_name;
        file       = (loc / file).string();
        if (output->reference)
        {
          auto& reference = output->reference->file;
          reference       = loc / reference;
          used.push_back(reference);
        }
        data.outputs.push_back(std::move(*output));
      };

      if (input.contains("output_file") && input.contains("monitors"))
      {
        add_output(input);
      }
      else if (input.contains("reference_file"))
      {
        throw std::invalid_argument("reference_file requires output_file and monitors");
      }
      if (const auto it = input.find("outputs"); it != input.end())
      {
        for (const auto& item : it->get_ref<const json::array_t&>())
        {
          add_output(item);
        }
      }

      // Detect aliases before opening any file for writing.
      for (const auto& output : data.outputs)
      {
        const fs::path file   = output.sink.file_name;
        const auto     target = fs::weakly_canonical(fs::absolute(file));
        for (const auto& path : used)
        {
          std::error_code ec;
          if (!path.empty() && (target == fs::weakly_canonical(fs::absolute(path)) || fs::equivalent(file, path, ec)))
          {
            throw std::invalid_argument("Output file must be distinct: " + file.string());
          }
        }
        used.push_back(file);
      }
      return data;
    }

    /**
     * @brief Wrapper function to parse @ref StudyData from JSON and configure it.
     *
     * This is a convenience overload which parses the JSON from the file at
     * the provided path.
     *
     * @param[in] file_path Path to the file to parse JSON from.
     *
     * @return Configured @ref StudyData object.
     */
    StudyData parseStudyData(const fs::path& file_path)
    {
      return parseStudyData(file_path, json::parse(openFile(file_path)));
    }

    /**
     * @brief Apply an event to the system.
     *
     * @param[in,out] sys System to apply the event to.
     * @param[in] event Event to apply to the system.
     */
    template <typename system>
    void applyEvent(system& sys, const SystemEvent& event)
    {
      using EventType = SystemEvent::Type;
      int ret         = 0;

      switch (event.type)
      {
      case EventType::FAULT_ON:
        ret = sys.getBus(event.bus)->setFault(true, event.R, event.X);
        break;
      case EventType::FAULT_OFF:
        ret = sys.getBus(event.bus)->clearFault();
        break;
      case EventType::IN_SERVICE:
        sys.getBranch(event.device)->setInService(true);
        break;
      case EventType::OUT_OF_SERVICE:
        sys.getBranch(event.device)->setInService(false);
        break;
      }

      if (ret != 0)
      {
        Log::error() << "Fault event failed for bus " << event.bus
                     << " at time " << event.time << '\n';
        throw std::runtime_error("Failed to apply system event");
      }
    }

    void checkCommandLine(int argc, const std::string& appName)
    {
      if (argc < 2)
      {
        Log::error() << "No input file provided\n"
                     << std::format(
                            "\n"
                            "Usage:\n"
                            "       {} <json-input-file>\n"
                            "\n"
                            "Please provide a json input file for the study to run.\n"
                            "\n",
                            appName);
        exit(1);
      }
    }

    Testing::TestStatus checkErrors(
        const StudyData& study_data,
        bool             print_results = true)
    {
      Testing::TestStatus result = true;
      for (const auto& output : study_data.outputs)
      {
        if (!output.reference)
        {
          continue;
        }
        const auto&         reference = *output.reference;
        const auto&         file      = output.sink.file_name;
        const auto          label     = "monitor file " + file + " vs reference file";
        Testing::TestStatus status(label.c_str());

        auto errorSet = Testing::compareCSV(file,
                                            reference.file,
                                            reference.error_type,
                                            reference.abs_err_threshold);

        // Print the errors
        if (print_results)
        {
          errorSet->display();
        }

        // Check against specified tolerance
        if (reference.tolerance.size() > 1)
        {
          if (reference.tolerance.size() != errorSet->var_errors.size())
          {
            throw std::invalid_argument("error_tolerance count does not match the monitored variables");
          }
          for (std::size_t i = 0; i < reference.tolerance.size(); ++i)
          {
            status *= errorSet->var_errors[i].max_value < reference.tolerance[i];
          }
        }
        else
        {
          status *= errorSet->total_error.max_value < reference.tolerance[0];
        }

        if (print_results)
        {
          status.report();
        }
        result *= status;
      }
      return result;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
