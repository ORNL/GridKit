#pragma once

#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <magic_enum/magic_enum.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace fs = ::std::filesystem;

    using Log = GridKit::Utilities::Logger;

    /// 10-90% rise time and 90-10% fall time of a fault [s]
    inline constexpr double DEFAULT_FAULT_TRANSITION_TIME = 1.0e-3;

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
      /// Fault rise or fall time [s]
      double      transition_time{DEFAULT_FAULT_TRANSITION_TIME};

      /// Whether the event applies or clears a fault, which needs no restart
      bool isFault() const
      {
        return type == Type::FAULT_ON || type == Type::FAULT_OFF;
      }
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
      /// path to output file
      fs::path                                       output_file;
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
    };

    using json = ::nlohmann::json;
    using Log  = ::GridKit::Utilities::Logger;

    inline constexpr double      DEFAULT_SOLVER_REL_TOL   = 1.0e-7;
    inline constexpr double      DEFAULT_SOLVER_ABS_TOL   = 1.0e-9;
    inline constexpr std::size_t DEFAULT_SOLVER_MAX_STEPS = 10000;
    inline constexpr double      DEFAULT_VERIFICATION_TOL = 1.0e-4;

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
      c.max_steps          = j.value("max_steps", DEFAULT_SOLVER_MAX_STEPS);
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
          event.transition_time = raw_event.value("rise_time", event.transition_time);
        }
        else if (event.type == EventType::FAULT_OFF)
        {
          event.transition_time = raw_event.value("fall_time", event.transition_time);
        }
      }

      if (j.contains("output_file"))
      {
        j.at("output_file").get_to(c.output_file);
      }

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

      auto csv        = ::GridKit::Model::VariableMonitorFormat::CSV;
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

      std::string model_output_file;
      // Find output file (CSV) specified in model input file
      for (const auto& sink : data.model_data.monitor_sink)
      {
        if (sink.format == csv && sink.delim == "," && sink.layout == data.output_layout)
        {
          model_output_file = sink.file_name;
        }
      }

      if (model_output_file.empty())
      {
        if (!data.output_file.empty())
        {
          // Add study output file to model if one did not already exist
          data.model_data.monitor_sink.emplace_back(csv, data.output_file, ",", data.output_layout);
        }
      }
      else
      {
        if (data.output_file.empty())
        {
          data.output_file = model_output_file;
        }
        else
        {
          // If model file already specifies a CSV output file, then the study
          // output file must be a symlink to the model output file
          if (exists(data.output_file))
          {
            if ((!is_symlink(data.output_file)) || (read_symlink(data.output_file) != model_output_file))
            {
              Log::error() << "Study output file not usable" << std::endl;
            }
          }
          else
          {
            fs::create_symlink(model_output_file, data.output_file);
          }
        }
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
     * @brief Schedule every fault event at its bus.
     *
     * @param[in,out] sys System to schedule the faults in.
     * @param[in] events Events in time order.
     *
     * @pre The simulation has not started, since a fault begins to rise before
     * its event time.
     */
    template <typename system>
    void scheduleFaults(system& sys, const std::vector<SystemEvent>& events)
    {
      for (const auto& event : events)
      {
        if (event.isFault())
        {
          if (event.bus == INVALID_INDEX<std::size_t>)
          {
            throw std::invalid_argument(std::format("Fault event at time {} requires a bus number", event.time));
          }
          const bool status = event.type == SystemEvent::Type::FAULT_ON;
          if (sys.getBus(event.bus)->setFault(status, event.R, event.X, event.time, event.transition_time) != 0)
          {
            throw std::invalid_argument(std::format("Invalid fault on bus {} at time {}", event.bus, event.time));
          }
        }
      }
    }

    /**
     * @brief Put the branch of a switching event in or out of service.
     *
     * @param[in,out] sys System to apply the event to.
     * @param[in] event Event to apply to the system.
     */
    template <typename system>
    void switchBranch(system& sys, const SystemEvent& event)
    {
      sys.getBranch(event.device)->setInService(event.type == SystemEvent::Type::IN_SERVICE);
    }

    /**
     * @brief Simulate a system through its events to the final time.
     *
     * The integrator stops at every event, so that a large step cannot pass
     * over a fault, but restarts only after a branch is switched.
     *
     * @param[in,out] ida Configured integrator of the system.
     * @param[in,out] sys System with its faults scheduled.
     * @param[in] study Study to simulate.
     */
    template <typename integrator, typename system>
    void simulate(integrator& ida, system& sys, const StudyData& study)
    {
      ida.initializeSimulation(0.0);
      for (const auto& event : study.events)
      {
        ida.setStopTime(event.time);
        ida.runSimulation(event.time, study.dt_monitor);
        if (!event.isFault())
        {
          switchBranch(sys, event);
          ida.initializeSimulation(event.time);
        }
      }
      ida.setStopTime(study.tmax);
      ida.runSimulation(study.tmax, study.dt_monitor);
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
