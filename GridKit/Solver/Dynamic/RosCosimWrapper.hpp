#pragma once

#include <cstddef>
#include <functional>
#include <memory>
#include <utility>
#include <vector>

#include <GridKit/LinearAlgebra/Solver/ResolveSystemSolver.hpp>
#include <GridKit/LinearAlgebra/Vector/Vector.hpp>
#include <GridKit/LinearAlgebra/Vector/VectorHandler.hpp>
#include <GridKit/MemoryUtilities/MemoryUtils.hpp>
#include <GridKit/Model/PowerElectronics/SubsystemModel.hpp>
#include <GridKit/ScalarTraits.hpp>
#include <GridKit/Solver/Dynamic/Native/AdaptiveStep.hpp>
#include <GridKit/Solver/Dynamic/Native/InfNorm.hpp>
#include <GridKit/Solver/Dynamic/Rosenbrock.hpp>

#include <resolve/SystemSolver.hpp>
#include <resolve/workspace/LinAlgWorkspaceCpu.hpp>

namespace AnalysisManager
{
  template <class ScalarT, typename IdxT>
  class CosimRosenbrock
  {
    using RealT            = typename GridKit::ScalarTraits<ScalarT>::RealT;
    using State            = GridKit::LinearAlgebra::Vector<ScalarT, IdxT>;
    using Subsystem        = GridKit::PowerElectronics::SubsystemModel<ScalarT, IdxT>;
    using MemorySpace      = GridKit::memory::MemorySpace;
    using VectorHandler    = GridKit::LinearAlgebra::VectorHandler<ScalarT, IdxT>;
    using ResolveSolver    = GridKit::LinearAlgebra::ResolveSystemSolver<ScalarT, IdxT>;
    using RosenbrockSolver = NativeDynamicSolver::Rosenbrock<ScalarT, IdxT>;
    using InfNorm          = NativeDynamicSolver::InfNorm<ScalarT, IdxT>;
    using AdaptiveStep     = NativeDynamicSolver::AdaptiveStep<RealT>;

  public:
    CosimRosenbrock(
        Subsystem*  model,
        MemorySpace memspace = MemorySpace::HOST)
      : model_(model),
        memspace_(memspace)
    {
      params_.starting_step_ = 1e-3;
      params_.max_steps_     = 10000;
    }

    void setTolerance(RealT tol)
    {
      tol_ = tol;
    }

    void setMaxSteps(IdxT max_steps)
    {
      params_.max_steps_ = max_steps;
    }

    int configureSimulation()
    {
      const size_t size = static_cast<size_t>(model_->size());

      // Setup the linear solver.
      resolve_solver_ = std::make_unique<ReSolve::SystemSolver>(&workspace_, "klu", "klu", "klu");
      linear_solver_  = std::make_unique<ResolveSolver>(*resolve_solver_);

      resolve_solver_->initialize();

      // Setup the error norm.
      typename InfNorm::Parameters norm_params;

      norm_params.rel_tol_ = tol_;
      norm_params.abs_tol_ = std::make_unique<State>(size);

      if (norm_params.abs_tol_->allocate(memspace_))
      {
        return -1;
      }

      norm_params.abs_tol_->setToConst(tol_, memspace_);

      error_norm_ = std::make_unique<InfNorm>(std::move(norm_params));

      if (error_norm_->allocate(size))
      {
        return -1;
      }

      // Setup the adaptive step controller.
      typename AdaptiveStep::Parameters step_params;

      step_controller_ = std::make_unique<AdaptiveStep>(step_params);

      // Setup the Rosenbrock integrator.
      solver_ = std::make_unique<RosenbrockSolver>(
          RosenbrockSolver::Tableau::rodas5p(),
          model_,
          *linear_solver_,
          vector_handler_,
          error_norm_.get(),
          memspace_);

      return solver_->allocate();
    }

    int initializeSimulation(RealT t0)
    {
      return solver_->initializeSimulation(t0);
    }

    int runSimulation(
        const std::vector<RealT>&         output_times,
        const std::function<void(RealT)>& callback)
    {
      return solver_->integrate(output_times, *step_controller_, params_, callback);
    }

  private:
    Subsystem*  model_;
    MemorySpace memspace_;
    RealT       tol_{1e-6};

    ReSolve::LinAlgWorkspaceCpu workspace_;
    VectorHandler               vector_handler_;

    std::unique_ptr<ReSolve::SystemSolver> resolve_solver_;
    std::unique_ptr<ResolveSolver>         linear_solver_;
    std::unique_ptr<InfNorm>               error_norm_;
    std::unique_ptr<AdaptiveStep>          step_controller_;

    typename RosenbrockSolver::Parameters params_;

    std::unique_ptr<RosenbrockSolver> solver_;
  };
} // namespace AnalysisManager
