#pragma once

#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <magic_enum/magic_enum.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/PhasorDynamics/StateData.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace fs = ::std::filesystem;

    using Log = GridKit::Utilities::Logger;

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
      /// Variables selected by class and case ID
      Model::MonitorSelection                        monitors;
      /// path to output file
      fs::path                                       output_file;
      /// format of the output file
      ::GridKit::Model::VariableMonitorFormat        output_format;
      /// delimiter of the output file in the CSV format
      std::string                                    output_delim;
      /// table layout of the output file
      ::GridKit::Model::VariableMonitorLayout        output_layout;
      /// path to reference file for validation
      fs::path                                       reference_file;
      /// Error tolerance (between output file and reference file)
      std::vector<double>                            error_tol;
      /// Type of total error (relative or absolute)
      Testing::ErrorType                             error_type;
      /// Smallest value at which to scale for relative error
      double                                         abs_err_threshold;
      /// Instance of model data
      SystemModelData<>                              model_data;
      /// Optional operating point, shared by every run of this study.
      std::optional<StateData<>>                     state;
    };

    using json = ::nlohmann::json;
    using Log  = ::GridKit::Utilities::Logger;

    inline constexpr double DEFAULT_SOLVER_REL_TOL   = 1.0e-7;
    inline constexpr double DEFAULT_SOLVER_ABS_TOL   = 1.0e-9;
    inline constexpr double DEFAULT_VERIFICATION_TOL = 1.0e-4;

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

      c.monitors = j.value("monitors", Model::MonitorSelection{});
      if (j.contains("output_file"))
      {
        j.at("output_file").get_to(c.output_file);
      }

      using OutputFormat = ::GridKit::Model::VariableMonitorFormat;
      if (j.contains("output_format"))
      {
        auto format_str  = j.at("output_format").get<std::string>();
        auto format_wrap = enum_cast<OutputFormat>(format_str, case_insensitive);
        if (!format_wrap.has_value())
        {
          Log::error() << "Invalid output format \"" << format_str << "\"; "
                       << "must be one of \"csv\", \"json\" or \"yaml\"\n";
        }
        c.output_format = format_wrap.value();
      }
      else
      {
        c.output_format = OutputFormat::CSV;
      }

      c.output_delim = j.value("output_delim", std::string(","));

      using OutputLayout = ::GridKit::Model::VariableMonitorLayout;
      if (j.contains("output_layout"))
      {
        auto layout_str  = j.at("output_layout").get<std::string>();
        auto layout_wrap = enum_cast<OutputLayout>(layout_str, case_insensitive);
        if (!layout_wrap.has_value())
        {
          Log::error() << "Invalid output layout \"" << layout_str << "\"; "
                       << "must be either \"wide\" or \"long\"";
        }
        c.output_layout = layout_wrap.value();
      }
      else
      {
        c.output_layout = OutputLayout::WIDE;
      }

      if (j.contains("reference_file"))
      {
        j.at("reference_file").get_to(c.reference_file);
      }

      if (j.contains("error_tolerance"))
      {
        auto& tolj = j.at("error_tolerance");
        if (tolj.is_array())
        {
          tolj.get_to(c.error_tol);
        }
        else
        {
          tolj.get_to(c.error_tol.emplace_back());
        }
      }
      else
      {
        c.error_tol.push_back(DEFAULT_VERIFICATION_TOL);
      }

      using ErrorType = Testing::ErrorType;
      if (j.contains("error_type"))
      {
        auto type_str  = j.at("error_type").get<std::string>();
        auto type_wrap = enum_cast<ErrorType>(type_str, case_insensitive);
        if (!type_wrap.has_value())
        {
          Log::error() << "Invalid error type \"" << type_str << "\"; "
                       << "must be either \"relative\" or \"absolute\"";
        }
        c.error_type = type_wrap.value();
      }
      else
      {
        c.error_type = ErrorType::RELATIVE;
      }

      c.abs_err_threshold = j.value("abs_err_threshold", Testing::DEFAULT_ABS_ERROR_THRESHOLD);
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
      if (!data.output_file.empty())
      {
        if (!data.output_file.is_absolute())
        {
          data.output_file = loc / data.output_file;
        }
      }
      if (!data.reference_file.empty())
      {
        if (!data.reference_file.is_absolute())
        {
          data.reference_file = loc / data.reference_file;
        }
      }

      // TODO: Support reference comparison for the long layout
      if (data.output_layout == ::GridKit::Model::VariableMonitorLayout::LONG && !data.reference_file.empty())
      {
        throw std::invalid_argument("reference_file is not supported with the long output_layout");
      }

      // The reference comparison reads comma separated values (CSV) file format.
      using OutputFormat   = ::GridKit::Model::VariableMonitorFormat;
      const bool comma_csv = data.output_format == OutputFormat::CSV
                             && data.output_delim == ",";
      if (!data.reference_file.empty() && !comma_csv)
      {
        throw std::invalid_argument(
            "reference_file requires comma delimited csv output");
      }

      data.model_data = parseSystemModelData(data.system_model_file);
      if (!data.state_file.empty())
      {
        data.state = parseState(data.state_file);
      }
      else
      {
        Log::summary() << "No state_file supplied. Using model defaults for initialization "
                          "(bus voltage Vr=1, Vi=0 and branch tap=1, phase=0).\n";
      }

      if (data.monitors.empty())
      {
        data.output_file.clear();
      }

      // The reference comparison needs recorded output.
      if (!data.reference_file.empty() && data.output_file.empty())
      {
        throw std::invalid_argument(
            "reference_file requires output_file and monitors");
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

    /// Apply the study to the assembled model before allocation binds its monitors.
    template <typename ScalarT, typename IdxT>
    void allocateSystem(SystemModel<ScalarT, IdxT>& sys, const StudyData& study)
    {
      if (study.state)
      {
        sys.applyState(*study.state);
      }
      if (!study.output_file.empty())
      {
        sys.addMonitorSink({.sink     = {.format    = study.output_format,
                                         .file_name = study.output_file.string(),
                                         .delim     = study.output_delim,
                                         .layout    = study.output_layout},
                            .monitors = study.monitors});
      }
      sys.allocate();
      if (!study.reference_file.empty() && !sys.monitoring())
      {
        throw std::invalid_argument("reference_file requires at least one matching monitor");
      }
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
      // Generate aggregate errors comparing variable output to reference solution
      auto func   = std::string{"monitor file vs reference file"};
      auto status = Testing::TestStatus{func.c_str()};

      const auto& out_file = study_data.output_file;
      const auto& ref_file = study_data.reference_file;
      if (!out_file.empty() && !ref_file.empty())
      {
        auto errorSet = Testing::compareCSV(out_file,
                                            ref_file,
                                            study_data.error_type,
                                            study_data.abs_err_threshold);

        // Print the errors
        if (print_results)
        {
          errorSet->display();
        }

        // Check against specified tolerance
        if (study_data.error_tol.size() > 1)
        {
          status *= study_data.error_tol.size() == errorSet->var_errors.size();
          for (std::size_t i = 0; i < study_data.error_tol.size(); ++i)
          {
            status *= errorSet->var_errors[i].max_value < study_data.error_tol[i];
          }
        }
        else
        {
          status *= errorSet->total_error.max_value < study_data.error_tol[0];
        }

        if (print_results)
        {
          status.report();
        }
      }
      return status;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
