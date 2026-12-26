/**
 * @file FaultSimulation.hpp
 * @brief Speed deviations after a fault, with exact derivatives in device parameters.
 */

#pragma once

#include <cstddef>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Solver/Dynamic/AdjointSimulation.hpp>

#include "AnalysisUtilities.hpp"

/**
 * @brief Time integral of the sum of the squared machine speed deviations of one solver file
 *
 * The events split the simulation into intervals.
 */
class FaultSimulation
{
public:
  /// Component label and parameter index
  using ParameterT = std::pair<std::string, std::size_t>;
  using StudyData  = GridKit::PhasorDynamics::StudyData;

  FaultSimulation(StudyData solver_file, const std::vector<ParameterT>& parameters)
    : objective_(0.0, solver_file.rel_tol, solver_file.abs_tol, solver_file.max_steps),
      derivatives_(0.0, solver_file.rel_tol, solver_file.abs_tol, solver_file.max_steps)
  {
    using GridKit::PhasorDynamics::GenrouSignalOutputs;
    using GridKit::PhasorDynamics::SignalObjectiveSignalInputs;

    for (const auto& machine : solver_file.model_data.genrou)
    {
      auto& speed                                             = solver_file.model_data.signal_objective.emplace_back();
      speed.device_class                                      = "SignalObjective";
      speed.disambiguation_string                             = machine.label();
      speed.signal_inputs[SignalObjectiveSignalInputs::input] = machine.signal_outputs.at(GenrouSignalOutputs::speed);
    }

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
        objective_.addInterval(addSystem(solver_file, num_events), end);

        auto& system = addSystem(solver_file, num_events);
        if (positions_.empty())
        {
          for (const auto& [label, index] : parameters)
          {
            positions_.push_back(system.getComponent(label)->getParameterOffset() + index);
          }
        }
        system.setSensitivityParameters(positions_);
        derivatives_.addInterval(system, end);
      }
      start = end;
    }
  }

  /// Simulate the fault for the parameter values `x`
  void evaluateObjective(const std::vector<double>& x)
  {
    setParameters(x);
    objective_.evaluateObjective();
  }

  /// Simulate the sensitivities forward and the adjoint variables backward
  void evaluateDerivatives(const std::vector<double>& x)
  {
    setParameters(x);
    derivatives_.evaluateDerivatives();
  }

  /// Values of the parameters in the case
  std::vector<double> parameterValues()
  {
    std::vector<double> values;
    for (const std::size_t position : positions_)
    {
      values.push_back(systems_.front()->param().getData()[position]);
    }
    return values;
  }

  double objective() const
  {
    return objective_.objective();
  }

  std::vector<double> gradient() const
  {
    std::vector<double> values;
    for (const std::size_t position : positions_)
    {
      values.push_back(derivatives_.gradient()[position]);
    }
    return values;
  }

  /// Lower triangle, row by row
  const std::vector<double>& hessian() const
  {
    return derivatives_.hessian();
  }

private:
  using SystemT     = GridKit::PhasorDynamics::SystemModel<double, std::size_t>;
  using SimulationT = AnalysisManager::Sundials::AdjointSimulation<double, std::size_t>;

  /// System after the first `num_events` events
  SystemT& addSystem(const StudyData& solver_file, std::size_t num_events)
  {
    auto& system = *systems_.emplace_back(std::make_unique<SystemT>(solver_file.model_data));
    system.allocate();
    for (std::size_t i = 0; i < num_events; ++i)
    {
      applyEvent(system, solver_file.events[i]);
    }
    return system;
  }

  void setParameters(const std::vector<double>& x)
  {
    for (auto& system : systems_)
    {
      for (std::size_t i = 0; i < positions_.size(); ++i)
      {
        system->param().getData()[positions_[i]] = x[i];
      }
      system->applyParameters();
    }
  }

  std::vector<std::unique_ptr<SystemT>> systems_;

  /// Positions of the parameters in the systems
  std::vector<std::size_t> positions_;

  SimulationT objective_; ///< Without sensitivities
  SimulationT derivatives_;
};
