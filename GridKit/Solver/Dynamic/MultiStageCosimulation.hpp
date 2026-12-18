#pragma once

#include <cassert>
#include <cmath>
#include <cstddef>
#include <functional>
#include <memory>
#include <optional>
#include <vector>

#include <sundials/sundials_types.h>

#include <GridKit/LinearAlgebra/Solver/LinearSolver.hpp>
#include <GridKit/LinearAlgebra/Solver/ResolveSystemSolver.hpp>
#include <GridKit/LinearAlgebra/Vector/Vector.hpp>
#include <GridKit/LinearAlgebra/Vector/VectorHandler.hpp>
#include <GridKit/MemoryUtilities/MemoryUtils.hpp>
#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Model/PowerElectronics/SubsystemModel.hpp>
#include <GridKit/ScalarTraits.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Solver/Dynamic/Rosenbrock.hpp>

#include "GridKit/Solver/Dynamic/Interpolation.hpp"
#include "GridKit/Solver/Dynamic/RosCosimWrapper.hpp"
#include <resolve/workspace/LinAlgWorkspaceCpu.hpp>

namespace AnalysisManager
{

  template <class ScalarT, typename IdxT>
  class MultiStageCosimulation
  {

  public:
    using State            = GridKit::LinearAlgebra::Vector<ScalarT, IdxT>;
    using RealT            = typename GridKit::ScalarTraits<ScalarT>::RealT;
    using Interpolant      = GridKit::LagrangeInterpolant<ScalarT, IdxT>;
    using System           = GridKit::PowerElectronics::SystemModel<ScalarT, IdxT>;
    using Subsystem        = GridKit::PowerElectronics::SubsystemModel<ScalarT, IdxT>;
    using MemorySpace      = GridKit::memory::MemorySpace;
    using CouplingMatrix   = std::vector<std::shared_ptr<State>>;
    using IdaSolver        = AnalysisManager::Sundials::Ida<ScalarT, IdxT>;
    using RosenbrockSolver = AnalysisManager::CosimRosenbrock<ScalarT, IdxT>;

    // Choice of sub-integrator
    enum class IntegratorType
    {
      IDA,
      Rosenbrock
    };

    struct CouplingOutput
    {
      IdxT local_idx;
      IdxT global_idx;
    };

    /// Model, integrators, and coupling data associated with a subsystem.
    struct SubsystemInfo
    {
      // Pointer to the subsystem model.
      Subsystem* model;

      // Local-to-global index mapping of coupling variables for this subsystem.
      std::vector<CouplingOutput> coupling_outputs;

      std::unique_ptr<IdaSolver>        ida_solver;        // IDA sub-integrator.
      std::unique_ptr<RosenbrockSolver> rosenbrock_solver; // Rosenbrock sub-integrator.

      // Coupling input values at stage points.
      CouplingMatrix coupling_mat_y;

      // Coupling input interpolants
      std::vector<std::unique_ptr<Interpolant>> interpolants_y;
    };

    MultiStageCosimulation(
        size_t      max_iterations,
        size_t      num_stages,
        RealT       tolerance,
        MemorySpace memspace = MemorySpace::HOST);

    ~MultiStageCosimulation();

    int allocate();

    int addSubsystems(Subsystem* subsys);

    int initializeSimulation(const std::vector<RealT>& time_points, State* y, State* yp = nullptr);

    int configureCosim(IntegratorType integrator = IntegratorType::IDA);

    int runSimulation(std::optional<std::function<void(const RealT t, const State&)>> step_callback = {});

    State& y()
    {
      return *y_;
    }

    State& yp()
    {
      return *yp_;
    }

  private:
    static void checkOutput(int retval, const char* function_name);

    int setupCouplingOutputs(IdxT global_size);

    int partitionStageSolve(size_t curr_stage, size_t next_stage, RealT t0, RealT dt);

    int distributeLocalVariables(const State& global_y, const State& global_yp, Subsystem* partition);

    int gatherLocalVariables(State& global_y, State& global_yp, Subsystem* partition);

    int distributeCouplingVariables(SubsystemInfo& subsystem, size_t num_stages);

    int distributeCouplingStage(SubsystemInfo& subsystem, size_t stage_idx);

    int gatherCouplingVariables(State& global_y, const SubsystemInfo& subsystem);

    int integrate(
        SubsystemInfo&            subsystem,
        const std::vector<RealT>& output_times,
        bool                      gather_full_solution);

    /**
     * @brief Communication and output times for the simulation.
     */
    std::vector<RealT> time_points_;

    /**
     * @brief Number of stages used by the co-simulation method.
     */
    size_t num_stages_;

    /**
     * @brief Maximum number of coupling iterations performed at each stage.
     */
    size_t max_iterations_;

    /**
     * @brief Number of subsystem partitions of the problem.
     */
    size_t num_partitions_{0};

    /**
     * @brief Current global states of the complete system.
     */
    std::shared_ptr<State> y_;

    /**
     * @brief Current global state derivatives of the complete system.
     */
    std::shared_ptr<State> yp_;

    /**
     * @brief Global system states associated with current co-simulation stages.
     */
    std::vector<std::unique_ptr<State>> curr_stages_y_;

    /**
     * @brief Memory space used for operations.
     */
    MemorySpace memspace_;

    /**
     * @brief Handler used to perform vector operations.
     */
    GridKit::LinearAlgebra::VectorHandler<ScalarT, IdxT> vector_handler_;

    /**
     * @brief Subsystem partitions that make up the complete system.
     */
    std::vector<SubsystemInfo> subsystems_;

    /**
     * @brief Integrator type used to simulate the subsystems.
     */
    IntegratorType integrator_type_{IntegratorType::IDA};

    /**
     * @brief IDA sub-integrator tolerance.
     */
    RealT tol_;
    /**
     * @brief maximum number of steps the sub-integrator can take at each step.
     */
    IdxT  max_steps_{10000};
  };
} // namespace AnalysisManager
