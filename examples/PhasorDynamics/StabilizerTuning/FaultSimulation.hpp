/**
 * @file FaultSimulation.hpp
 * @brief Speed deviations after a fault, with exact derivatives in device parameters.
 */

#pragma once

#include <algorithm>
#include <cstddef>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>

#include "AnalysisUtilities.hpp"

/**
 * @brief Time integral of the sum of the squared machine speed deviations of one solver file
 *
 * The events split the simulation into intervals. The states and their
 * sensitivities pass through the intervals forward, and the adjoint variables
 * backward.
 */
class FaultSimulation
{
public:
  /// Component label and parameter index
  using ParameterT = std::pair<std::string, std::size_t>;

  FaultSimulation(const GridKit::PhasorDynamics::StudyData& solver_file, const std::vector<ParameterT>& parameters)
    : gradient_(parameters.size()),
      hessian_(parameters.size() * (parameters.size() + 1) / 2)
  {
    double start = 0.0;
    for (std::size_t num_events = 0; num_events <= solver_file.events.size(); ++num_events)
    {
      double end = solver_file.tmax;
      if (num_events < solver_file.events.size())
      {
        end = solver_file.events[num_events].time;
      }
      if (end > start)
      {
        objective_intervals_.push_back(std::make_unique<Interval>(solver_file, num_events, start, end, parameters, false));
        derivative_intervals_.push_back(std::make_unique<Interval>(solver_file, num_events, start, end, parameters, true));
      }
      start = end;
    }
  }

  /// Simulate the fault for the parameter values `x`
  void evaluateObjective(const std::vector<double>& x)
  {
    objective_         = 0.0;
    Interval* previous = nullptr;
    for (auto& interval : objective_intervals_)
    {
      interval->initialize(x, previous);
      interval->ida.runSimulationQuadrature(interval->end);
      objective_ += interval->ida.getIntegral()[0];
      previous    = interval.get();
    }
  }

  /**
   * @brief Simulate the sensitivities forward and the adjoint variables backward
   *
   * @pre evaluateObjective() was called, for the number of steps to store.
   */
  void evaluateDerivatives(const std::vector<double>& x)
  {
    Interval* previous = nullptr;
    for (std::size_t k = 0; k < derivative_intervals_.size(); ++k)
    {
      auto& interval     = *derivative_intervals_[k];
      auto  stored_steps = static_cast<std::size_t>(STORED_STEPS_FACTOR * objective_intervals_[k]->numSteps());
      interval.simulateForward(x, previous, stored_steps);
      while (interval.ida.getNumCheckpoints() > 0)
      {
        stored_steps *= 2;
        interval.simulateForward(x, previous, stored_steps);
      }
      previous = &interval;
    }

    std::fill(gradient_.begin(), gradient_.end(), 0.0);
    std::fill(hessian_.begin(), hessian_.end(), 0.0);

    Interval* next = nullptr;
    for (auto it = derivative_intervals_.rbegin(); it != derivative_intervals_.rend(); ++it)
    {
      auto& interval = **it;
      if (next != nullptr)
      {
        interval.system.yB().copyFromExternal(next->system.yB());
        interval.system.ypB().copyFromExternal(next->system.ypB());
        interval.system.initializeSensitivity();
      }
      interval.ida.initializeBackwardSimulation(interval.end, next == nullptr);
      interval.ida.runBackwardSimulation(interval.start);

      const double* integral = interval.ida.getAdjointIntegral();
      for (std::size_t i = 0; i < gradient_.size(); ++i)
      {
        gradient_[i] -= integral[interval.parameters[i]];
      }
      for (std::size_t i = 0; i < hessian_.size(); ++i)
      {
        hessian_[i] -= integral[interval.system.sizeParams() + i];
      }
      next = &interval;
    }

    for (auto& interval : derivative_intervals_)
    {
      interval->ida.deleteAdjoint();
    }
  }

  /// Values of the parameters in the case
  std::vector<double> parameterValues()
  {
    auto& interval = *objective_intervals_.front();

    std::vector<double> values;
    for (const std::size_t position : interval.parameters)
    {
      values.push_back(interval.system.param().getData()[position]);
    }
    return values;
  }

  double objective() const
  {
    return objective_;
  }

  const std::vector<double>& gradient() const
  {
    return gradient_;
  }

  /// Lower triangle, row by row
  const std::vector<double>& hessian() const
  {
    return hessian_;
  }

private:
  /// The sensitivities mostly change the number of steps by a few percent
  static constexpr double STORED_STEPS_FACTOR = 1.2;

  /// System between two events
  struct Interval
  {
    using StudyData = GridKit::PhasorDynamics::StudyData;

    Interval(const StudyData&               solver_file,
             std::size_t                    num_events,
             double                         start_time,
             double                         end_time,
             const std::vector<ParameterT>& selected,
             bool                           derivatives)
      : start(start_time),
        end(end_time),
        system(solver_file.model_data),
        ida(&system)
    {
      using GridKit::PhasorDynamics::GenrouSignalOutputs;

      system.allocate();

      std::vector<std::size_t> speeds;
      for (const auto& machine : solver_file.model_data.genrou)
      {
        speeds.push_back(machine.signal_outputs.at(GenrouSignalOutputs::speed));
      }
      system.setSquaredObjective(speeds);

      for (const auto& [label, index] : selected)
      {
        parameters.push_back(system.getComponent(label)->getParameterOffset() + index);
      }

      ida.setTolerance(solver_file.rel_tol, solver_file.abs_tol);
      ida.setQuadratureTolerance(solver_file.rel_tol, solver_file.abs_tol);
      ida.setBackwardTolerance(solver_file.rel_tol, solver_file.abs_tol);
      ida.setBackwardQuadratureTolerance(solver_file.rel_tol, solver_file.abs_tol);
      ida.setMaxSteps(solver_file.max_steps);
      ida.setBackwardMaxSteps(solver_file.max_steps);
      ida.configureSimulation();
      if (derivatives)
      {
        system.setSensitivityParameters(parameters);
        ida.configureSensitivity();
        ida.configureAdjoint();
      }
      ida.configureQuadrature();

      for (std::size_t i = 0; i < num_events; ++i)
      {
        applyEvent(system, solver_file.events[i]);
      }
    }

    /// Start from the end of the previous interval, or else from the state of the case
    void initialize(const std::vector<double>& x, const Interval* previous)
    {
      for (std::size_t i = 0; i < parameters.size(); ++i)
      {
        system.param().getData()[parameters[i]] = x[i];
      }
      system.applyParameters();

      if (previous != nullptr)
      {
        ida.setInitialCondition(previous->ida);
      }
      else
      {
        ida.getDefaultInitialCondition();
      }
      ida.initializeSimulation(start, true);
      ida.initializeQuadrature();
    }

    void simulateForward(const std::vector<double>& x, const Interval* previous, std::size_t stored_steps)
    {
      ida.deleteAdjoint();
      ida.initializeAdjoint(stored_steps);
      initialize(x, previous);
      ida.runForwardSimulation(end);
    }

    double numSteps() const
    {
      return static_cast<double>(ida.getStats().num_steps_);
    }

    double start;
    double end;

    GridKit::PhasorDynamics::SystemModel<double, std::size_t> system;
    AnalysisManager::Sundials::Ida<double, std::size_t>       ida;

    /// Positions of the selected parameters in the system
    std::vector<std::size_t> parameters;
  };

  std::vector<std::unique_ptr<Interval>> objective_intervals_;
  std::vector<std::unique_ptr<Interval>> derivative_intervals_;

  double              objective_{0.0};
  std::vector<double> gradient_;
  std::vector<double> hessian_;
};
