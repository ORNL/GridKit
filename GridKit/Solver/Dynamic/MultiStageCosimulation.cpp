#include "MultiStageCosimulation.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <vector>

#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Solver/Dynamic/Interpolation.hpp>
#include <GridKit/Solver/Dynamic/Rosenbrock.hpp>

namespace AnalysisManager
{

  /**
   * @brief Construct a multi-stage co-simulation solver.
   *
   * @param max_iterations Maximum number of iterations per stage.
   * @param num_stages Number of co-simulation stages.
   * @param tolerance Subsystem integration tolerance.
   * @param memspace Memory space used for computations.
   * @throws std::invalid_argument If the number of stages or iterations is zero.
   */
  template <class ScalarT, typename IdxT>
  MultiStageCosimulation<ScalarT, IdxT>::MultiStageCosimulation(
      size_t      max_iterations,
      size_t      num_stages,
      RealT       tolerance,
      MemorySpace memspace)
    : num_stages_(num_stages),
      max_iterations_(max_iterations),
      memspace_(memspace),
      tol_(tolerance)
  {
    if (num_stages_ == 0)
    {
      throw std::invalid_argument("MultiStageCosimulation requires at least one stage.");
    }

    if (max_iterations_ == 0)
    {
      throw std::invalid_argument("MultiStageCosimulation requires at least one iteration.");
    }
  }

  template <class ScalarT, typename IdxT>
  MultiStageCosimulation<ScalarT, IdxT>::~MultiStageCosimulation() = default;

  /**
   * @brief Register a subsystem and update the partition count.
   *
   * @param subsys Subsystem to register.
   * @return Zero on success.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::addSubsystems(Subsystem* subsys)
  {
    subsystems_.push_back({subsys, {}, nullptr, nullptr, {}, {}});
    num_partitions_ = subsystems_.size();

    return 0;
  }

  /**
   * @brief Allocate subsystem models, coupling states, interpolants, and global solution vectors.
   *
   * Identify subsystem coupling outputs and initialize the allocated state vectors to zero.
   *
   * @return Zero on success.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::allocate()
  {
    curr_stages_y_.resize(num_stages_);

    IdxT global_size = 0;

    for (auto& subsystem : subsystems_)
    {
      auto* model = subsystem.model;

      model->allocate();
      model->tagDifferentiable();
      const auto extern_size = model->getExternSize();
      const auto intern_size = model->getInternalSize();

      // One coupling state per interpolation point.
      subsystem.coupling_mat_y.resize(num_stages_);

      for (size_t stage = 0; stage < num_stages_; ++stage)
      {
        subsystem.coupling_mat_y[stage] = std::make_shared<State>(extern_size);
        subsystem.coupling_mat_y[stage]->allocate(memspace_);
        subsystem.coupling_mat_y[stage]->setToZero(memspace_);
      }

      subsystem.interpolants_y.resize(num_stages_ + 1);

      for (size_t stage = 1; stage <= num_stages_; ++stage)
      {
        CouplingMatrix cols_y(subsystem.coupling_mat_y.begin(), subsystem.coupling_mat_y.begin() + static_cast<std::ptrdiff_t>(stage));

        // Placeholder interval [0, 1]; overwritten at each stage solve.
        subsystem.interpolants_y[stage] = std::make_unique<Interpolant>(
            cols_y,
            static_cast<RealT>(0),
            static_cast<RealT>(1),
            GridKit::NodeType::Chebyshev,
            memspace_);
      }

      global_size += static_cast<IdxT>(intern_size);
    }

    for (size_t stage = 0; stage < num_stages_; ++stage)
    {
      curr_stages_y_[stage] = std::make_unique<State>(global_size);
      curr_stages_y_[stage]->allocate(memspace_);
      curr_stages_y_[stage]->setToZero(memspace_);
    }

    setupCouplingOutputs(global_size);

    y_  = std::make_shared<State>(global_size);
    yp_ = std::make_shared<State>(global_size);

    y_->allocate(memspace_);
    yp_->allocate(memspace_);

    y_->setToZero(memspace_);
    yp_->setToZero(memspace_);

    return 0;
  }

  /**
   * @brief Configure the selected time integrator for each subsystem.
   *
   * @param integrator Type of integrator to use for co-simulation.
   * @return Zero on success, or -1 if the integrator type is unsupported.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::configureCosim(
      IntegratorType integrator)
  {
    integrator_type_ = integrator;

    for (auto& subsystem : subsystems_)
    {
      auto* model = subsystem.model;

      switch (integrator_type_)
      {
      case IntegratorType::IDA:
      {
        subsystem.ida_solver = std::make_unique<IdaSolver>(model);
        subsystem.ida_solver->setMaxSteps(max_steps_);
        subsystem.ida_solver->setTolerance(tol_);
        subsystem.ida_solver->configureSimulation();
        break;
      }
      case IntegratorType::Rosenbrock:
      {

        subsystem.rosenbrock_solver = std::make_unique<RosenbrockSolver>(subsystem.model, memspace_);
        subsystem.rosenbrock_solver->setMaxSteps(max_steps_);
        subsystem.rosenbrock_solver->setTolerance(tol_);
        subsystem.rosenbrock_solver->configureSimulation();
        break;
      }
      default:
      {
        return -1;
      }
      }
    }

    return 0;
  }

  /**
   * @brief Identify subsystem internal variables required by other subsystems
   * as coupling inputs.
   *
   * Store the local and global indices of each coupling output.
   *
   * @param global_size Number of global state variables.
   * @return Zero on success.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::setupCouplingOutputs(IdxT global_size)
  {
    std::vector<size_t> counter(static_cast<size_t>(global_size), 0);

    for (const auto& subsystem : subsystems_)
    {
      for (const auto index : subsystem.model->getExternalDataIndices())
      {
        ++counter[static_cast<size_t>(index)];
      }
    }

    for (auto& subsystem : subsystems_)
    {
      subsystem.coupling_outputs.clear();

      auto* model = subsystem.model;

      for (size_t i = 0; i < model->getInternalSize(); ++i)
      {
        const auto index = model->getNodeConnection(i);

        if (counter[static_cast<size_t>(index)] > 0)
        {
          subsystem.coupling_outputs.push_back({static_cast<IdxT>(i), index});
        }
      }
    }

    return 0;
  }

  /**
   * @brief Initialize the subsystems and global solution for co-simulation.
   *
   * Use the provided initial conditions or gather them from the initialized subsystems.
   *
   * @param time_points Communication time points.
   * @param y Optional initial global state vector.
   * @param yp Initial global state derivative vector, required if y is provided.
   * @return Zero on success.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::initializeSimulation(
      const std::vector<RealT>& time_points,
      State*                    y,
      State*                    yp)
  {

    y_->copyFromExternal(*y, memspace_, memspace_);

    if (yp != nullptr)
    {
      yp_->copyFromExternal(*yp, memspace_, memspace_);
    }

    time_points_ = time_points;

    return 0;
  }

  /**
   * @brief Run the multi-stage co-simulation over the prescribed time intervals.
   *
   * Advance the solution through all stages of each communication interval
   * and invoke the optional callback at the end of each interval.
   *
   * @param step_callback Optional callback receiving the time and solution.
   * @return Zero on success.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::runSimulation(std::optional<std::function<void(const RealT t, const State&)>> step_callback)
  {

    for (size_t t_idx = 0; t_idx + 1 < time_points_.size(); t_idx++)
    {
      const RealT t  = time_points_[t_idx];
      const RealT dt = time_points_[t_idx + 1] - time_points_[t_idx];

      curr_stages_y_[0]->copyFromExternal(*y_, memspace_);

      for (size_t curr_stage = 1; curr_stage <= num_stages_; ++curr_stage)
      {
        const size_t next_stage = curr_stage + 1;
        checkOutput(partitionStageSolve(curr_stage, next_stage, t, dt), "partitionStageSolve");
      }

      if (step_callback)
      {
        (*step_callback)(t + dt, *y_);
      }
    }
    return 0;
  }

  /**
   * @brief Distribute global state variables and their derivatives to a subsystem.
   *
   * @param global_y Global state vector.
   * @param global_yp Global state derivative vector.
   * @param model Subsystem receiving the local variables.
   * @return Zero on success.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::distributeLocalVariables(const State& global_y, const State& global_yp, Subsystem* model)
  {
    const auto* global_y_data  = global_y.getData(memspace_);
    const auto* global_yp_data = global_yp.getData(memspace_);

    auto* y_data  = model->y().getData(memspace_);
    auto* yp_data = model->yp().getData(memspace_);

    for (size_t i = 0; i < model->getInternalSize(); ++i)
    {
      const auto index = model->getNodeConnection(i);

      y_data[i]  = global_y_data[index];
      yp_data[i] = global_yp_data[index];
    }

    model->y().setDataUpdated(memspace_);
    model->yp().setDataUpdated(memspace_);

    return 0;
  }

  /**
   * @brief Gather subsystem internal variables and their derivatives into the global state.
   *
   * @param global_y Global state vector.
   * @param global_yp Global state derivative vector.
   * @param model Subsystem providing the local variables.
   * @return Zero on success.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::gatherLocalVariables(State& global_y, State& global_yp, Subsystem* model)
  {
    auto* global_y_data  = global_y.getData(memspace_);
    auto* global_yp_data = global_yp.getData(memspace_);

    const auto* y_data  = model->y().getData(memspace_);
    const auto* yp_data = model->yp().getData(memspace_);

    for (size_t i = 0; i < model->getInternalSize(); ++i)
    {
      const auto g      = model->getNodeConnection(i);
      global_y_data[g]  = y_data[i];
      global_yp_data[g] = yp_data[i];
    }

    return 0;
  }

  /**
   * @brief Distribute coupling variables to a subsystem across all active stages.
   *
   * @param subsystem Subsystem receiving the coupling variables.
   * @param num_stages Number of stages to distribute.
   * @return Zero on success.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::distributeCouplingVariables(
      SubsystemInfo& subsystem, size_t num_stages)
  {
    for (size_t stage_idx = 0; stage_idx < num_stages; ++stage_idx)
    {
      distributeCouplingStage(subsystem, stage_idx);
    }

    return 0;
  }

  /**
   * @brief Distribute global coupling variables to a subsystem at a given stage.
   *
   * @param subsystem Subsystem receiving the coupling variables.
   * @param stage_idx Index of the coupling stage.
   * @return Zero on success.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::distributeCouplingStage(
      SubsystemInfo& subsystem,
      size_t         stage_idx)
  {
    const auto& external_indices = subsystem.model->getExternalDataIndices();
    const auto* source_data_y    = curr_stages_y_[stage_idx]->getData(memspace_);

    auto& coupling_stage_y = *subsystem.coupling_mat_y[stage_idx];
    auto* coupling_y_data  = coupling_stage_y.getData(memspace_);

    for (size_t external_idx = 0; external_idx < external_indices.size(); ++external_idx)
    {
      const auto global_idx = external_indices[external_idx];

      coupling_y_data[external_idx] = source_data_y[global_idx];
    }

    coupling_stage_y.setDataUpdated(memspace_);

    return 0;
  }

  /**
   * @brief Gather subsystem coupling outputs into the global state.
   *
   * @param global_y Global state vector.
   * @param subsystem Subsystem providing the coupling outputs.
   * @return Zero on success.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::gatherCouplingVariables(
      State&               global_y,
      const SubsystemInfo& subsystem)
  {
    auto*       global_y_data = global_y.getData(memspace_);
    const auto* y_data        = subsystem.model->y().getData(memspace_);

    for (const auto& [local_idx, global_idx] : subsystem.coupling_outputs)
    {
      global_y_data[global_idx] = y_data[local_idx];
    }

    return 0;
  }

  template <class ScalarT, typename IdxT>
  void MultiStageCosimulation<ScalarT, IdxT>::checkOutput(int retval, const char* function_name)
  {
    if (retval != 0)
    {
      GridKit::Utilities::Logger::error() << function_name << " failed with flag " << retval << ".\n";

      throw std::runtime_error(std::string(function_name) + " failed");
    }
  }

  /**
   * @brief Solve a co-simulation stage through iterative subsystem integration.
   *
   * Distribute initial conditions and coupling variables, construct forcing
   * functions, and integrate subsystems in parallel. Gather only coupling
   * outputs at intermediate stages and the full solution at the final stage
   * and iteration.
   *
   * @param curr_stage Current interpolation stage.
   * @param next_stage Next interpolation stage.
   * @param t0 Start time of the communication interval.
   * @param dt Communication step size.
   * @return Zero on success, or a nonzero integration failure code.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::partitionStageSolve(
      size_t curr_stage, size_t next_stage, RealT t0, RealT dt)
  {
    assert(curr_stage >= 1 && curr_stage <= num_stages_);
    assert(next_stage == curr_stage + 1);

    const auto curr_output_times = Interpolant::getPhysicalOutputTimes(std::max(curr_stage, static_cast<size_t>(2)), t0, dt);
    const auto next_output_times = Interpolant::getPhysicalOutputTimes(next_stage, t0, dt);

    const size_t num_iterations = curr_stage == 1 ? 1 : max_iterations_;

    for (size_t iteration = 0; iteration < num_iterations; iteration++)
    {
      const bool  is_last_iteration    = (iteration + 1 == num_iterations);
      const auto& output_times         = is_last_iteration ? next_output_times : curr_output_times;
      const bool  gather_full_solution = (curr_stage == num_stages_) && is_last_iteration;

#pragma omp parallel for schedule(dynamic)
      for (size_t subsystem_idx = 0; subsystem_idx < num_partitions_; ++subsystem_idx)
      {
        auto& subsystem = subsystems_[subsystem_idx];
        auto* model     = subsystem.model;

        distributeLocalVariables(*y_, *yp_, model);
        distributeCouplingVariables(subsystem, curr_stage);

        auto* poly_y = subsystem.interpolants_y[curr_stage].get();

        poly_y->setTimeInterval(t0, dt);

        model->setForcingFunction([poly_y, model](ScalarT t)
                                  { poly_y->evaluate(t, model->getExternalDataY()); });
      }

      // Per-partition status so integrator failures are not silently dropped.
      std::vector<int> status(num_partitions_, 0);

      // #pragma omp parallel for schedule(dynamic)
      for (size_t subsystem_idx = 0; subsystem_idx < num_partitions_; ++subsystem_idx)
      {
        status[subsystem_idx] = integrate(subsystems_[subsystem_idx], output_times, gather_full_solution);
      }

      for (size_t subsystem_idx = 0; subsystem_idx < num_partitions_; ++subsystem_idx)
      {
        checkOutput(status[subsystem_idx], "Integrate");
      }

      const size_t num_output_times = output_times.size() - static_cast<size_t>(gather_full_solution);

      for (size_t i = 1; i < num_output_times; ++i)
      {
        curr_stages_y_[i]->setDataUpdated(memspace_);
      }

      if (gather_full_solution)
      {
        y_->setDataUpdated(memspace_);
        yp_->setDataUpdated(memspace_);
      }
    }

    return 0;
  }

  /**
   * @brief Integrate a subsystem and gather its solution at prescribed time points.
   *
   * @param subsystem Subsystem information.
   * @param output_times Integration time points, including the initial time.
   * @param gather_full_solution Whether this is the final stage and final iteration,
   *        in which case the full subsystem solution is gathered at the final time
   *        point instead of only the coupling outputs.
   * @return 0 on success, nonzero on failure.
   */
  template <class ScalarT, typename IdxT>
  int MultiStageCosimulation<ScalarT, IdxT>::integrate(
      SubsystemInfo&            subsystem,
      const std::vector<RealT>& output_times,
      bool                      gather_full_solution)
  {
    if (output_times.size() < 2)
    {
      return 0;
    }

    auto gather_solution = [&](size_t time_idx)
    {
      if (gather_full_solution && time_idx + 1 == output_times.size())
      {
        gatherLocalVariables(*y_, *yp_, subsystem.model);
      }
      else
      {
        gatherCouplingVariables(*curr_stages_y_[time_idx], subsystem);
      }
    };

    switch (integrator_type_)
    {
    case IntegratorType::IDA:
    {
      auto* solver = subsystem.ida_solver.get();

      solver->getDefaultInitialCondition();
      solver->initializeSimulation(output_times.front(), true);

      for (size_t time_idx = 1; time_idx < output_times.size(); ++time_idx)
      {
        const int retval = solver->runSimulation(output_times[time_idx], 0.0);

        if (retval != 0)
        {
          return retval;
        }

        gather_solution(time_idx);
      }

      return 0;
    }
    case IntegratorType::Rosenbrock:
    {
      auto* solver = subsystem.rosenbrock_solver.get();
      subsystem.model->yp().setToZero();
      const int retval = solver->initializeSimulation(output_times.front());

      if (retval != 0)
      {
        return retval;
      }

      const std::vector<RealT> times(output_times.begin() + 1, output_times.end());

      size_t time_idx = 1;

      const int status = solver->runSimulation(times, [&](RealT t)
                                               { gather_solution(time_idx++); });

      if (status != 0)
      {
        return status;
      }
      // TODO: Ensure that the maximum number of steps is not exceeded here.
      return time_idx == output_times.size() ? 0 : -1;
    }
    default:
      return -1;
    }
  }

  template class MultiStageCosimulation<double, int>;

} // namespace AnalysisManager
