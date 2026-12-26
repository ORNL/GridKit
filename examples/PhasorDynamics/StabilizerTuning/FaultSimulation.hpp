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
 * The events split the simulation into intervals. The gradient in all given
 * parameters takes one adjoint simulation. The Hessian also takes the
 * sensitivities, so it is for the selected parameters only.
 */
class FaultSimulation
{
public:
  /// Component label and parameter index
  using ParameterT = std::pair<std::string, std::size_t>;
  using StudyData  = GridKit::PhasorDynamics::StudyData;

  FaultSimulation(StudyData solver_file, const std::vector<ParameterT>& parameters)
    : solver_file_(std::move(solver_file)),
      objective_(0.0, solver_file_.rel_tol, solver_file_.abs_tol, solver_file_.max_steps),
      derivatives_(0.0, solver_file_.rel_tol, solver_file_.abs_tol, solver_file_.max_steps)
  {
    addSpeeds(solver_file_.model_data.genrou);
    addSpeeds(solver_file_.model_data.gensal);
    addIntervals(objective_);

    for (const auto& [label, index] : parameters)
    {
      positions_.push_back(systems_.front()->getComponent(label)->getParameterOffset() + index);
    }
  }

  /// Keep the parameters at the positions `selection` of the given ones
  void selectParameters(const std::vector<std::size_t>& selection)
  {
    std::vector<std::size_t> positions;
    for (const std::size_t i : selection)
    {
      positions.push_back(positions_[i]);
    }
    positions_ = positions;
    addIntervals(derivatives_, positions_);
  }

  /// Simulate the fault for the parameter values `x`
  void evaluateObjective(const std::vector<double>& x)
  {
    setParameters(x);
    objective_.evaluateObjective();
  }

  /// Gradient at the case, by an adjoint simulation without sensitivities
  std::vector<double> evaluateCaseGradient()
  {
    objective_.evaluateDerivatives();
    return selectedGradient(objective_);
  }

  /// Simulate the sensitivities forward and the adjoint variables backward
  void evaluateDerivatives(const std::vector<double>& x)
  {
    setParameters(x);
    derivatives_.evaluateDerivatives();
  }

  double objective() const
  {
    return objective_.objective();
  }

  std::vector<double> gradient() const
  {
    return selectedGradient(derivatives_);
  }

  /// Lower triangle, row by row
  const std::vector<double>& hessian() const
  {
    return derivatives_.hessian();
  }

private:
  using SystemT     = GridKit::PhasorDynamics::SystemModel<double, std::size_t>;
  using SimulationT = AnalysisManager::Sundials::AdjointSimulation<double, std::size_t>;

  /// Integrate the squared speed deviation of each machine
  template <typename MachineDataT>
  void addSpeeds(const std::vector<MachineDataT>& machines)
  {
    using GridKit::PhasorDynamics::SignalObjectiveSignalInputs;

    for (const auto& machine : machines)
    {
      auto& speed                                             = solver_file_.model_data.signal_objective.emplace_back();
      speed.device_class                                      = "SignalObjective";
      speed.disambiguation_string                             = machine.label();
      speed.signal_inputs[SignalObjectiveSignalInputs::input] = machine.signal_outputs.at(MachineDataT::SignalOutputs::speed);
    }
  }

  /// Add the intervals between the events, with sensitivities in the parameters at `positions`
  void addIntervals(SimulationT& simulation, const std::vector<std::size_t>& positions = {})
  {
    const auto& events = solver_file_.events;
    double      start  = 0.0;
    for (std::size_t num_events = 0; num_events <= events.size(); ++num_events)
    {
      double end = solver_file_.tmax;
      if (num_events < events.size())
      {
        end = events[num_events].time;
      }
      if (end > start)
      {
        auto& system = *systems_.emplace_back(std::make_unique<SystemT>(solver_file_.model_data));
        system.allocate();
        for (std::size_t i = 0; i < num_events; ++i)
        {
          applyEvent(system, events[i]);
        }
        system.setSensitivityParameters(positions);
        simulation.addInterval(system, end);
      }
      start = end;
    }
  }

  std::vector<double> selectedGradient(const SimulationT& simulation) const
  {
    std::vector<double> values;
    for (const std::size_t position : positions_)
    {
      values.push_back(simulation.gradient()[position]);
    }
    return values;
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

  StudyData                             solver_file_;
  std::vector<std::unique_ptr<SystemT>> systems_;

  /// Positions of the parameters in the systems
  std::vector<std::size_t> positions_;

  SimulationT objective_; ///< Without sensitivities
  SimulationT derivatives_;
};
