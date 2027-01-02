#pragma once

#include <cmath>
#include <cstddef>
#include <ctime>
#include <deque>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <magic_enum/magic_enum.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Constants.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/FunctionSignalSource.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelDataJSONParser.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Model/Signals/SignalInlet.hpp>
#include <GridKit/Model/VariableMonitor.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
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
      /// Case device and optional breaker input
      std::string device;
      std::string device_class{"Branch"};
      std::string port;
      /// Signal rise or fall time [s]
      double      transition_time{1.0e-3};

      bool rising() const
      {
        return type == Type::FAULT_ON || type == Type::OUT_OF_SERVICE;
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

      /// Print results for this individual study
      bool print_results{true};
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
        event.bus = raw_event.value("bus", INVALID_INDEX<std::size_t>);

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
        if (event.type == EventType::OUT_OF_SERVICE || event.type == EventType::IN_SERVICE)
        {
          raw_event.at("device").get_to(event.device);
          event.device_class = raw_event.value("class", event.device_class);
          event.port         = raw_event.value("port", std::string{});
        }
        event.transition_time = raw_event.value(event.rising() ? "rise_time" : "fall_time", event.transition_time);
      }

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
        applyState(data.state_file, data.model_data);
      }
      else
      {
        Log::summary() << "No state_file supplied. Using model defaults for initialization "
                          "(bus voltage Vr=1, Vi=0 and branch tap=1, phase=0).\n";
      }

      // An omitted `monitors` selects no variables. With none selected, the
      // output file is cleared so that the applications add no monitor sink.
      const auto monitors = input.value("monitors", json::object());
      if (!applyMonitors(monitors, data.model_data))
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
        const StudyData&        study_data,
        std::span<const double> transition_times = {})
    {
      // Generate aggregate errors comparing variable output to reference solution
      Testing::TestStatus status{"monitor file vs reference file"};

      const auto& out_file = study_data.output_file;
      const auto& ref_file = study_data.reference_file;
      if (!out_file.empty() && !ref_file.empty())
      {
        auto errorSet = Testing::compareCSV(out_file,
                                            ref_file,
                                            study_data.error_type,
                                            study_data.abs_err_threshold,
                                            transition_times);

        // Print the errors
        if (study_data.print_results)
        {
          errorSet->display();
        }

        // Check against specified tolerance
        if (study_data.error_tol.size() == 1)
        {
          status *= errorSet->total_error.max_value < study_data.error_tol[0];
        }
        else if (study_data.error_tol.size() == errorSet->var_errors.size())
        {
          for (std::size_t i = 0; i < study_data.error_tol.size(); ++i)
          {
            status *= errorSet->var_errors[i].max_value < study_data.error_tol[i];
          }
        }
        else
        {
          throw std::invalid_argument(
              "Specify one error tolerance or one per monitored variable");
        }

        if (study_data.print_results)
        {
          status.report();
        }
      }
      return status;
    }

    struct EventSchedule
    {
      std::deque<Signals::SignalConnector<double, std::size_t>> signals;
      std::set<double>                                          stops;
      std::vector<double>                                       transition_times;
    };

    /// Connect scheduled fault and trip inputs before allocating the system.
    inline void configureEvents(const StudyData&                  study,
                                SystemModel<double, std::size_t>& sys,
                                EventSchedule&                    events)
    {
      using ScalarT   = double;
      using IdxT      = std::size_t;
      using SystemT   = SystemModel<ScalarT, IdxT>;
      using BusT      = Bus<ScalarT, IdxT>;
      using BranchT   = Branch<ScalarT, IdxT>;
      using InletT    = Signals::SignalInlet<ScalarT, IdxT>;
      using Output    = FunctionSignalSourceSignalOutputs;
      using EventType = SystemEvent::Type;
      using Target    = std::pair<SystemT*, InletT*>;

      struct SignalChange
      {
        double target;
        double rate;
      };

      // The sigmoid takes 2 ln(9) / MU to go from 10% to 90%.
      const double width = 2.0 * std::log(9.0) / Math::MU<double>;

      std::map<Target, std::map<double, SignalChange>> changes;
      std::map<BusT*, std::pair<double, double>>       impedances;

      for (const auto& event : study.events)
      {
        if (!(0.0 <= event.time && event.time <= study.tmax))
        {
          throw std::invalid_argument(std::format(
              "Event time {} is outside [0, {}]", event.time, study.tmax));
        }
        if (!(event.transition_time > 0.0) || !std::isfinite(event.transition_time))
        {
          throw std::invalid_argument("Transition time must be positive and finite");
        }

        events.stops.insert(event.time);
        auto schedule = [&](SystemT* owner, InletT& input)
        {
          if (input.connected())
          {
            throw std::invalid_argument(std::format("Event at t = {} targets an already connected input", event.time));
          }
          changes[{owner, &input}][event.time] = {event.rising() ? 1.0 : 0.0, width / event.transition_time};
        };

        if (event.type == EventType::FAULT_ON || event.type == EventType::FAULT_OFF)
        {
          if (event.bus == INVALID_INDEX<IdxT>)
          {
            throw std::invalid_argument(std::format("Fault event at time {} requires a bus number", event.time));
          }
          const auto context       = std::format("Bus {} at t = {}: ", event.bus, event.time);
          const auto [owner, base] = sys.findBus(event.bus);
          if (!base)
          {
            throw std::invalid_argument(context + "unknown bus");
          }
          if (owner->numSubsystems() != 0)
          {
            throw std::invalid_argument(context + "cannot schedule a fault on an external bus");
          }
          auto* bus = dynamic_cast<BusT*>(base);
          if (!bus)
          {
            throw std::invalid_argument(context + "no fault input");
          }

          schedule(owner, bus->getPorts().in[BusSignalInputs::fault]);
          if (event.rising())
          {
            const auto impedance   = std::pair{event.R, event.X};
            const auto [it, first] = impedances.emplace(bus, impedance);
            if (first && bus->setFaultImpedance(event.R, event.X) != 0)
            {
              throw std::invalid_argument(context + "invalid fault impedance");
            }
            if (it->second != impedance)
            {
              throw std::invalid_argument(context + "inconsistent fault impedance");
            }
          }
          continue;
        }

        const auto label           = event.device_class + "_" + event.device;
        const auto [owner, device] = sys.findComponent(label);
        if (!device)
        {
          throw std::invalid_argument("Unknown device " + label);
        }

        if (auto* branch = dynamic_cast<BranchT*>(device))
        {
          using Input = BranchSignalInputs;
          if (!event.port.empty() && event.port != "trip1" && event.port != "trip2")
          {
            throw std::invalid_argument(label + " expects trip1 or trip2");
          }
          if (event.port.empty() || event.port == "trip1")
          {
            schedule(owner, branch->getPorts().in[Input::trip1]);
          }
          if (event.port.empty() || event.port == "trip2")
          {
            schedule(owner, branch->getPorts().in[Input::trip2]);
          }
          continue;
        }

        if (!event.port.empty() && event.port != "trip")
        {
          throw std::invalid_argument(label + " expects trip");
        }

        InletT* trip = nullptr;
        ComponentLibrary<>::forEach(
            [&trip, component = device]<typename ModelT, typename DataT>(
                std::type_identity<ModelT>, std::type_identity<DataT>, const auto&)
            {
              using Input = typename DataT::SignalInputs;
              if constexpr (requires { Input::trip; })
              {
                if (auto* model = dynamic_cast<ModelT*>(component))
                {
                  trip = &model->getPorts().in[Input::trip];
                }
              }
            });
        if (!trip)
        {
          throw std::invalid_argument(label + " has no trip input");
        }
        schedule(owner, *trip);
      }

      for (auto& [target, steps] : changes)
      {
        const auto [owner, input] = target;
        auto function             = [steps = std::move(steps)](double t)
        {
          double value = 0.0;
          for (const auto& [time, change] : steps)
          {
            value += Math::sigmoid(change.rate * (t - time)) * (change.target - value);
          }
          return value;
        };

        auto& signal = events.signals.emplace_back();
        auto* source = new FunctionSignalSource<ScalarT, IdxT>();
        owner->addComponent(source);
        source->setFunction(Output::sr, std::move(function));
        source->getPorts().out[Output::sr].connect(&signal);
        input->connect(&signal);
      }

      events.transition_times.assign(events.stops.begin(), events.stops.end());
      events.stops.insert(study.tmax);
    }

    /// Run one study with IDA and compare against the reference, if supplied.
    inline Testing::TestStatus runSimulation(const StudyData& study)
    {
      using ScalarT = double;
      using IdxT    = std::size_t;

      EventSchedule              events;
      SystemModel<ScalarT, IdxT> sys(study.model_data);
      configureEvents(study, sys, events);

      if (!study.output_file.empty())
      {
        sys.addMonitorSink({.format    = study.output_format,
                            .file_name = study.output_file.string(),
                            .delim     = study.output_delim,
                            .layout    = study.output_layout});
      }
      sys.allocate();

      // Configure IDA
      AnalysisManager::Sundials::Ida<ScalarT, IdxT> ida(&sys);
      ida.setTolerance(study.rel_tol, study.abs_tol);
      ida.setFixedStep(study.dt_fixed);
      ida.setMaxSteps(study.max_steps);
      ida.setMaxOrder(study.max_order);
      ida.setConsistentICType(study.consistent_ic_type);
      ida.configureSimulation();

      // Run simulation
      const auto start = std::clock();
      ida.initializeSimulation(0.0);

      for (double time : events.stops)
      {
        if (time > 0.0)
        {
          ida.setStopTime(time);
          ida.runSimulation(time, study.dt_monitor);
        }
      }
      const auto elapsed = static_cast<double>(std::clock() - start) / CLOCKS_PER_SEC;

      sys.stopMonitor();
      auto status = checkErrors(study, events.transition_times);

      if (study.print_results)
      {
        Log::summary() << "Complete in " << elapsed << " seconds\n";
        Log::summary() << "IDA reached t = " << study.tmax << '\n';
        if (study.output_file.empty() || study.reference_file.empty())
        {
          Log::summary() << "The solution was not compared to a reference\n";
        }
      }
      return status;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
