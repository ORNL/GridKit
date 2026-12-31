#pragma once

#include <chrono>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <GridKit/Model/VariableMonitorController.hpp>
#include <GridKit/Utilities/EnumMap.hpp>

namespace AnalysisManager
{
  /// Solver variables and when to sample them.
  struct SolverSelection
  {
    enum class Sampling
    {
      OUTPUT,
      ACCEPTED_STEP
    };

    std::vector<std::string> variables;
    Sampling                 sampling{Sampling::OUTPUT};
  };

  using SolverMonitorSpec = GridKit::Model::MonitorSpec<SolverSelection>;

  /// Initialization and failures go to both kinds of solver output.
  enum class SolverSample
  {
    OUTPUT,
    STEP,
    ALL
  };

  /// Solver sinks share counters and timers, with independent columns and sampling.
  template <typename solver_type, GridKit::Utilities::SizedEnum variable_type>
  class SolverMonitor final : public GridKit::Model::VariableMonitorBase
  {
    using SolverT     = solver_type;
    using VariableT   = variable_type;
    using Clock       = std::chrono::steady_clock;
    using Values      = GridKit::Utilities::EnumMap<VariableT, double>;
    using ControllerT = GridKit::Model::VariableMonitorController<double>;

    double                                       time_{};
    Clock::time_point                            start_{};
    Values                                       values_;
    Values                                       offsets_;
    GridKit::Utilities::EnumMap<VariableT, bool> enabled_;

  public:
    using MonitorSpec = SolverMonitorSpec;

    ControllerT outputs{time_};
    ControllerT steps{time_};

    SolverMonitor()
      : VariableMonitorBase(SolverT::monitor_class, "0")
    {
    }

    /// Resolve the solver's variable names before configuring instrumentation.
    void addSink(const MonitorSpec& spec)
    {
      GridKit::Model::ModelMonitorSpec output{.sink = spec.sink};
      auto&                            names     = output.monitors[device_class_][id_];
      const auto&                      requested = spec.monitors.variables;
      if (requested.size() == 1 && requested.front() == "*")
      {
        for (auto variable : GridKit::Utilities::enum_values<VariableT>())
        {
          enabled_[variable] = true;
          names.emplace_back(GridKit::Utilities::enum_name(variable));
        }
      }
      else
      {
        names = requested;
        for (const auto& name : names)
        {
          const auto variable = GridKit::Utilities::enum_cast<VariableT>(name);
          if (!variable)
          {
            throw std::invalid_argument("Unknown solver monitor '" + name + "'");
          }
          enabled_[*variable] = true;
        }
      }
      auto& rows = spec.monitors.sampling == SolverSelection::Sampling::ACCEPTED_STEP ? steps : outputs;
      rows.addSink(std::move(output));
    }

    void start()
    {
      for (auto* rows : {&outputs, &steps})
      {
        if (rows->hasSinks())
        {
          rows->addMonitor(this);
          rows->start();
        }
      }
    }

    void stop()
    {
      outputs.stop();
      steps.stop();
    }

    bool enabled(VariableT variable) const
    {
      return enabled_[variable];
    }

    double& operator[](VariableT variable)
    {
      return values_[variable];
    }

    /// Solver counters restart at initialization. Timers span all restarts.
    void restart()
    {
      offsets_ = values_;
    }

    void count(VariableT variable, auto value)
    {
      values_[variable] = offsets_[variable] + static_cast<double>(value);
    }

    void print(double time, SolverSample sample)
    {
      time_ = time;
      if (enabled(VariableT::wall_seconds))
      {
        const auto now = Clock::now();
        if (start_ == Clock::time_point{})
        {
          start_ = now;
        }
        values_[VariableT::wall_seconds] = std::chrono::duration<double>(now - start_).count();
      }
      if (sample != SolverSample::STEP && !outputs.empty())
      {
        outputs.print();
      }
      if (sample != SolverSample::OUTPUT && !steps.empty())
      {
        steps.print();
      }
    }

    /// Count calls and measure elapsed time independently.
    class Timer
    {
    public:
      Timer(SolverMonitor* monitor, VariableT calls, VariableT seconds)
        : seconds_(monitor && monitor->enabled(seconds) ? &(*monitor)[seconds] : nullptr)
      {
        if (monitor && monitor->enabled(calls))
        {
          ++(*monitor)[calls];
        }
        if (seconds_)
        {
          start_ = Clock::now();
        }
      }

      ~Timer()
      {
        if (seconds_)
        {
          *seconds_ += std::chrono::duration<double>(Clock::now() - start_).count();
        }
      }

    private:
      double*           seconds_;
      Clock::time_point start_;
    };

  private:
    std::span<const std::string_view> names() const override
    {
      static constexpr auto names = magic_enum::enum_names<VariableT>();
      return names;
    }

    GetterT getter(std::size_t index) const override
    {
      return [this, variable = static_cast<VariableT>(index)]
      { return values_[variable]; };
    }
  };
} // namespace AnalysisManager
