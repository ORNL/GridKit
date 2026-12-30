
#include "Ida.hpp"

#include <utility>
#ifdef GRIDKIT_ENABLE_MPI
#include <nvector/nvector_mpiplusx.h>
#include <sunlinsol/sunlinsol_spgmr.h>

#include <GridKit/Parallel/Exchange.hpp>
#endif
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
#include "BlockKlu.hpp"
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <format>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

#include <idas/idas.h>
#include <idas/idas_ls.h>
#include <sunnonlinsol/sunnonlinsol_newton.h>

#include <GridKit/Model/EvaluationView.hpp>
#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

#include "ParallelVector.hpp"

namespace AnalysisManager
{

  namespace Sundials
  {

    template <class ScalarT, typename IdxT>
    Ida<ScalarT, IdxT>::Ida(GridKit::Model::Evaluator<ScalarT, IdxT>* model, GridKit::Parallel::Exchange* exchange)
      : DynamicSolver<ScalarT, IdxT>(model)
    {
      int retval = 0;

      // Create the SUNDIALS context that all SUNDIALS objects require
#ifdef GRIDKIT_ENABLE_MPI
      exchange_ = exchange;
      view_     = dynamic_cast<GridKit::Model::EvaluationView<ScalarT>*>(model);
      if (exchange && !view_)
        throw std::invalid_argument("Distributed IDA requires a model with evaluation views");
      retval = SUNContext_Create(exchange ? exchange->comm() : SUN_COMM_NULL, &context_);
#else
      if (exchange)
        throw std::invalid_argument("MPI support was not enabled");
      retval = SUNContext_Create(SUN_COMM_NULL, &context_);
#endif
      checkOutput(retval, "SUNContext");
      solver_ = IDACreate(context_);
    }

    /**
     * @brief Destroy the Ida< Scalar T,  Idx T>:: Ida object
     *
     * @note if sysmodel is freed before this will fail. May want something agnostic to this
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    Ida<ScalarT, IdxT>::~Ida()
    {
      deleteQuadrature();
      deleteAdjoint();
      deleteSimulation();
      deleteBackwardSimulation();
      SUNContext_Free(&context_);
    }

    /// Refresh the Newton matrix at a stop so a restart preserves the algebraic constraints.
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::NewtonSolver::solve(SUNNonlinearSolver solver, N_Vector y0, N_Vector y, N_Vector weights, sunrealtype tol, sunbooleantype setup, void* mem)
    {
      const auto& newton = *static_cast<NewtonSolver*>(static_cast<SUNNonlinearSolverContent_Newton>(solver->content)->ctest_data);
      if (!setup && std::isfinite(newton.stop_time))
      {
        sunrealtype time;
        sunrealtype step;
        if (IDAGetCurrentTime(mem, &time) != IDA_SUCCESS || IDAGetCurrentStep(mem, &step) != IDA_SUCCESS)
        {
          return SUN_ERR_OP_FAIL;
        }
        // Use the same roundoff allowance as IDA at a stop time.
        constexpr sunrealtype ROUNDOFF = 100 * std::numeric_limits<sunrealtype>::epsilon();
        setup                          = std::abs(time - newton.stop_time) <= ROUNDOFF * (std::abs(time) + std::abs(step));
      }
      return SUNNonlinSolSolve_Newton(solver, y0, y, weights, tol, setup, mem);
    }

    /**
     * @brief Convergence test of the Newton iteration from the rate of its updates.
     *
     * The first update converges when its norm is within the tolerance, so a
     * linear step takes one iteration. A later update converges when the
     * error that the rate predicts is within the tolerance, and an iteration
     * whose rate exceeds 0.9 fails so that the step is retried.
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::NewtonSolver::convergenceTest(SUNNonlinearSolver solver, N_Vector, N_Vector delta, sunrealtype tol, N_Vector weights, void* data)
    {
      static constexpr sunrealtype MAX_RATE = 0.9;

      int iteration;
      if (SUNNonlinSolGetCurIter(solver, &iteration) != SUN_SUCCESS)
      {
        return SUN_ERR_OP_FAIL;
      }

      auto& newton = *static_cast<NewtonSolver*>(data);
      newton.norm  = N_VWrmsNorm(delta, weights);
      if (!std::isfinite(newton.norm))
      {
        return SUN_NLS_CONV_RECVR;
      }
      if (iteration == 0)
      {
        newton.first_norm = newton.norm;
        if (newton.norm <= tol)
        {
          return SUN_SUCCESS;
        }
        return SUN_NLS_CONTINUE;
      }

      const auto rate = std::pow(newton.norm / newton.first_norm, sunrealtype{1} / iteration);
      if (rate > MAX_RATE)
      {
        return SUN_NLS_CONV_RECVR;
      }
      if (rate * newton.norm <= (1 - rate) * tol)
      {
        return SUN_SUCCESS;
      }
      return SUN_NLS_CONTINUE;
    }

    /**
     * @brief Configure the simulation
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::configureSimulation()
    {
      int retval = 0;
#if defined(GRIDKIT_ENABLE_MPI) && defined(GRIDKIT_ENABLE_SUNDIALS_SPARSE)
      jacobian_seconds_ = 0;
#endif

      // Allocate solution vectors
      if (!std::in_range<sunindextype>(model_->size()) || model_->size() <= 0)
        throw std::overflow_error("IDA dimension outside SUNDIALS index range");
      const auto n = static_cast<sunindextype>(model_->size());
#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
      {
        const auto ghosts = exchange_->ghosts();
        if (static_cast<size_t>(n) <= ghosts)
          throw std::invalid_argument("Every rank must own variables");
        uint64_t global = static_cast<uint64_t>(n) - ghosts;
        MPI_Allreduce(MPI_IN_PLACE, &global, 1, MPI_UINT64_T, MPI_SUM, exchange_->comm());
        GridKit::Parallel::checkedIndex<sunindextype>(global);
        const auto owned = n - static_cast<sunindextype>(ghosts);
        local_y_         = makeParallelVector(owned, model_->y().getData() + ghosts, context_);
        local_yp_        = makeParallelVector(owned, model_->yp().getData() + ghosts, context_);
        checkAllocation(local_y_, "MPI+X state");
        checkAllocation(local_yp_, "MPI+X derivative");
        yy_ = N_VMake_MPIPlusX(exchange_->comm(), local_y_, context_);
        yp_ = N_VMake_MPIPlusX(exchange_->comm(), local_yp_, context_);
      }
      else
#endif
          if (dynamic_cast<GridKit::Model::EvaluationView<ScalarT>*>(model_))
      {
        yy_ = makeParallelVector(n, model_->y().getData(), context_);
        yp_ = makeParallelVector(n, model_->yp().getData(), context_);
      }
      else
      {
        yy_ = N_VNew_Serial(n, context_);
        checkAllocation(yy_, "N_VNew_Serial");
        yp_ = N_VClone(yy_);
      }
      checkAllocation(yy_, "IDA state");
      checkAllocation(yp_, "IDA derivative");

      // get initial conditions
      this->getDefaultInitialCondition();

      // Create vectors to store restart initial condition
      yy0_ = N_VClone(yy_);
      checkAllocation((void*) yy0_, "N_VClone");
      yp0_ = N_VClone(yp_);
      checkAllocation((void*) yp0_, "N_VClone");

      // Dummy initial time; will be overridden.
      const RealT t0 = 0.0;

      // Allocate and initialize IDA workspace
      auto  residual = this->Residual;
      void* data     = model_;
#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
      {
        residual = distributedResidual;
        data     = this;
      }
#endif
      retval = IDAInit(solver_, residual, t0, yy_, yp_);
      checkOutput(retval, "IDAInit");
      retval = IDASetUserData(solver_, data);
      checkOutput(retval, "IDASetUserData");

      // Tag differential variables
      tag_ = N_VClone(yy_);
      checkAllocation((void*) tag_, "N_VClone");
      model_->tagDifferentiable();
      copyVec(model_->tag(), tag_);

      retval = IDASetId(solver_, tag_);
      checkOutput(retval, "IDASetId");

      setIDAOptions(solver_, time_step_, rel_tol_, abs_tol_override_, max_steps_, max_order_, suppress_alg_);

      // Without the algebraic variables in the error test, the Newton iteration alone bounds their error, and only at the steps
      if (time_step_ == 0 && suppress_alg_)
      {
        auto& newton  = newton_solver_;
        newton.solver = SUNNonlinSol_Newton(yy_, context_);
        checkAllocation(newton.solver, "SUNNonlinSol_Newton");
        checkOutput(IDASetNonlinearSolver(solver_, newton.solver), "IDASetNonlinearSolver");
        checkOutput(SUNNonlinSolSetConvTestFn(newton.solver, NewtonSolver::convergenceTest, &newton),
                    "SUNNonlinSolSetConvTestFn");
        checkOutput(SUNNonlinSolSetGetUpdateNormFn(newton.solver, NewtonSolver::getUpdateNorm, &newton),
                    "SUNNonlinSolSetGetUpdateNormFn");
        newton.solver->ops->solve = NewtonSolver::solve;
      }

      // Set up linear solver
      return this->configureLinearSolver();
    }

    /**
     * @brief Configure the linear solver
     *
     * @note This currently uses pre-processor directives to set dense or sparse
     * linear solvers
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::configureLinearSolver()
    {
#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
      {
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
        block_klu_ = true;
        for (auto [local, global] : exchange_->interface())
        {
          interface_.push_back(GridKit::Parallel::checkedIndex<sunindextype>(local));
        }
        return configureLinearSolverSparse();
#else
        linearSolver_ = SUNLinSol_SPGMR(yy_, SUN_PREC_NONE, 0, context_);
        checkAllocation(linearSolver_, "SUNLinSol_SPGMR");
        checkOutput(IDASetLinearSolver(solver_, linearSolver_, nullptr), "IDASetLinearSolver");
        checkOutput(IDASetJacTimes(solver_, distributedJacobian, distributedProduct), "IDASetJacTimes");
        return 0;
#endif
      }
#endif

      int retval = 0;

/// Todo - Implement a cleaner way to handle the Sparse versus Dense solvers
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
      if (model_->hasJacobian())
      {
        this->configureLinearSolverSparse();
      }
      else
      {
        this->configureLinearSolverDense();
      }
#else
      /// Todo - Improve error handling capabilities and hasJacobian_ ownership
      if (model_->hasJacobian())
      {
        Log::warning() << "SUNDIALS is not configured with KLU, but the model has a (sparse) Jacobian. "
                       << "Falling back to dense Jacobian.\n";
      }
      this->configureLinearSolverDense();
#endif

      return retval;
    }

#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
    /**
     * @brief Configure a sparse linear solver
     *
     * @note This method is only available if SUNDIALS is configured with KLU
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::configureLinearSolverSparse()
    {
      int retval = 0;

      if (!std::in_range<sunindextype>(model_->getCsrJacobian()->getNnz()))
        throw std::overflow_error("Jacobian exceeds SUNDIALS index range");
      sunindextype n   = static_cast<sunindextype>(model_->size());
      sunindextype nnz = static_cast<sunindextype>(model_->getCsrJacobian()->getNnz());

      if (block_klu_)
      {
        if (!dynamic_cast<GridKit::Model::EvaluationView<ScalarT>*>(model_))
        {
          throw std::invalid_argument("Block KLU requires a fixed CSR pattern");
        }
        auto* matrix  = model_->getCsrJacobian();
        auto* rows    = matrix->getRowData();
        auto* columns = matrix->getColData();
        JacobianMat_  = BlockKlu::createMatrix(context_);
        checkAllocation(JacobianMat_, "BlockKlu::createMatrix");
        linearSolver_ = BlockKlu::create({rows, rows + n + 1}, {columns, columns + nnz}, matrix->getValues(), context_, {}, interface_);
        checkAllocation(linearSolver_, "BlockKlu::create");
#ifdef GRIDKIT_ENABLE_MPI
        if (exchange_)
        {
          BlockKlu::setExchange(linearSolver_, *exchange_);
        }
#endif
        if (measure_parts_)
        {
          BlockKlu::measure(linearSolver_);
        }
      }
      else
      {
        JacobianMat_ = SUNSparseMatrix(n, n, nnz, CSR_MAT, context_);
        checkAllocation((void*) JacobianMat_, "SUNSparseMatrix");

        if (dynamic_cast<GridKit::Model::EvaluationView<ScalarT>*>(model_))
        {
          auto* csr = model_->getCsrJacobian();
          std::copy_n(csr->getRowData(), n + 1, SUNSparseMatrix_IndexPointers(JacobianMat_));
          std::copy_n(csr->getColData(), nnz, SUNSparseMatrix_IndexValues(JacobianMat_));
          // IDA calls SUNMatZero before Jac. Every slot is overwritten, and the pattern is fixed.
          JacobianMat_->ops->zero = [](SUNMatrix) -> SUNErrCode
          { return SUN_SUCCESS; };
        }

        linearSolver_ = SUNLinSol_KLU(yy_, JacobianMat_, context_);
        checkAllocation((void*) linearSolver_, "SUNLinSol_KLU");

        // Set the ordering in KLU to approximate minimum degree (AMD) approach.
        retval = SUNLinSol_KLUSetOrdering(linearSolver_, 0);
        checkOutput(retval, "SUNLinSol_KLUSetOrdering");
      }
      retval = IDASetLinearSolver(solver_, linearSolver_, JacobianMat_);
      checkOutput(retval, "IDASetLinearSolver");

      auto jacobian = this->Jac;
#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
      {
        jacobian = [](RealT t, RealT cj, N_Vector y, N_Vector yp, N_Vector f, SUNMatrix, void* data, N_Vector, N_Vector, N_Vector)
        { return distributedJacobian(t, y, yp, f, cj, data); };
      }
#endif
      retval = IDASetJacFn(solver_, jacobian);
      checkOutput(retval, "IDASetJacFn");

      return retval;
    }
#endif

    /**
     * @brief Configure a dense linear solver
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::configureLinearSolverDense()
    {
      int retval = 0;

      JacobianMat_ = SUNDenseMatrix(static_cast<sunindextype>(model_->size()),
                                    static_cast<sunindextype>(model_->size()),
                                    context_);
      checkAllocation((void*) JacobianMat_, "SUNDenseMatrix");

      linearSolver_ = SUNLinSol_Dense(yy_, JacobianMat_, context_);
      checkAllocation((void*) linearSolver_, "SUNLinSol_Dense");

      retval = IDASetLinearSolver(solver_, linearSolver_, JacobianMat_);
      checkOutput(retval, "IDASetLinearSolver");
      if (time_step_ != 0)
        checkOutput(IDASetJacFn(solver_, fixedStepJacobian), "IDASetJacFn");

      return retval;
    }

    /**
     * @brief Get default initial condition
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::getDefaultInitialCondition()
    {
      if (model_->initialize() != 0)
      {
        throw std::runtime_error("Model initialization failed");
      }

      copyVec(model_->y(), yy_);
      copyVec(model_->yp(), yp_);

      return 0;
    }

    /**
     * @brief Initialize the simulation
     *
     * @tparam ScalarT
     * @tparam IdxT
     *
     * @param[in] t0 Initial time.
     * @param[in] findConsistent Whether or not to find a consistent set of
     *                           initial conditions.
     *
     * @return Return code.
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::initializeSimulation(RealT t0, bool findConsistent)
    {
      if (model_->hasHistory() && t0 != 0)
      {
        throw std::invalid_argument("A model with history starts at time zero");
      }
      t_init_         = t0;
      time_           = t0;
      previous_stats_ = {};
      ic_seconds_     = 0;
      return restart(findConsistent);
    }

    /**
     * @brief Resume from the values of the model at the time that the
     *        integration reached, after a group of events.
     *
     * @param[in] findConsistent Whether the events change a value at once.
     * @param[in] correction_tol Optional weighted L2 target for this event's IC solve.
     * @return Return code.
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::restartSimulation(bool findConsistent, std::optional<RealT> correction_tol)
    {
      t_init_            = time_;
      const bool arrival = applyArrivals();
      return resume(arrival || findConsistent, findConsistent ? correction_tol : std::nullopt);
    }

    /// Apply the arrivals at the present time, and return whether a value jumps
    template <class ScalarT, typename IdxT>
    bool Ida<ScalarT, IdxT>::applyArrivals()
    {
      const bool jump = model_->nextArrival() <= time_ + timeTolerance(time_) && model_->applyArrival(time_);
#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
        return exchange_->any(jump);
#endif
      return jump;
    }

    /**
     * @brief Restart from the values of the model.
     *
     * Where no value jumps, the integration goes on with its last step. The
     * step IDA would choose is small enough to turn the error of the
     * interpolated state into voltages that stop the Newton iteration.
     *
     * @param[in] jump Whether a value jumps, so that the state needs
     *                 consistent initial conditions.
     * @param[in] correction_tol Optional weighted L2 target for a commanded jump.
     * @return The status of the last IDA call.
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::resume(bool jump, std::optional<RealT> correction_tol)
    {
      copyVec(model_->y(), yy_);
      copyVec(model_->yp(), yp_);
      previous_stats_ = getStats();
      if (trace_steps_)
        GridKit::Utilities::Logger::summary() << std::format("IDA restart t={:.17g} steps={} jump={}\n", time_, previous_stats_.num_steps_, jump);

      RealT step = 0;
      if (!jump)
      {
        checkOutput(IDAGetLastStep(solver_, &step), "IDAGetLastStep");
      }
      checkOutput(IDASetInitStep(solver_, step), "IDASetInitStep");
      return restart(jump, correction_tol);
    }

    /**
     * @brief Restart the integration at the present time from the solution vectors.
     *
     * The monitor output times keep their origin, so a restart within a
     * simulation does not move them.
     *
     * @param[in] findConsistent Whether IDA computes consistent initial conditions.
     * @param[in] correction_tol Optional weighted L2 target for a commanded jump.
     * @return The status of the last IDA call.
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::restart(bool findConsistent, std::optional<RealT> correction_tol)
    {
      root_ = false;

      int retval = IDAReInit(solver_, time_, yy_, yp_);
      checkOutput(retval, "IDAReInit");

      // IDA keeps a stop time that a root reached first
      if (newton_solver_.stop_time <= time_ + timeTolerance(time_))
      {
        checkOutput(IDAClearStopTime(solver_), "IDAClearStopTime");
        newton_solver_.stop_time = std::numeric_limits<RealT>::infinity();
      }

      // The roots of the model may change between restarts
#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
      {
        retval = IDARootInit(solver_, exchange_->setRoots(static_cast<size_t>(model_->sizeRoots())), distributedRoots);
      }
      else
#endif
      {
        if (!std::in_range<int>(model_->sizeRoots()))
          throw std::overflow_error("IDA root count exceeds integer range");
        retval = IDARootInit(solver_, static_cast<int>(model_->sizeRoots()), Roots);
      }
      checkOutput(retval, "IDARootInit");

      // Find a consistent set of initial conditions for DAE
      if (findConsistent)
      {
        const int   consistentICType = getIDAConsistentICType();
        const RealT scale            = time_step_ == 0 ? 1 : FIXED_STEP_TOL_FAC;
        if (correction_tol)
          setICTolerances(solver_, scale, correction_tol);
        const auto start  = std::chrono::steady_clock::now();
        retval            = IDACalcIC(solver_, consistentICType, time_ + 0.1);
        ic_seconds_      += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        // Restore before checking the IDA status, including failed IC solves.
        if (correction_tol)
          setICTolerances(solver_, scale);
        checkOutput(retval, "IDACalcIC");

        retval = IDAGetConsistentIC(solver_, yy_, yp_);
        checkOutput(retval, "IDAGetConsistentIC");
      }

      bool update = findConsistent || model_->monitoring() || model_->hasHistory();
#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
        update = exchange_->any(update);
#endif
      if (update)
      {
        updateModelState(time_);
      }
      if (model_->hasHistory())
      {
        model_->acceptStep(time_, true);
      }
      if (model_->monitoring())
      {
        model_->printMonitoredVariables();
      }

      return retval;
    }

    /**
     * @brief Set the stopping time for IDA.
     *
     * @param[in] time Stopping time to set.
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setStopTime(RealT time)
    {
      checkOutput(IDASetStopTime(solver_, time), "IDASetStopTime");
      newton_solver_.stop_time = time;
    }

    /// IDA clips its next step to the active stop before returning in one-step mode.
    /// A step short of an arrival may cancel it by reaching the flank of a pulse.
    /// Defer that stop until the proposed step can reach it. The first step after
    /// initialization or a restart has no proposal yet.
    template <class ScalarT, typename IdxT>
    typename Ida<ScalarT, IdxT>::RealT Ida<ScalarT, IdxT>::historyStop(RealT arrival, RealT tf) const
    {
      if (arrival >= tf || time_step_ != 0)
        return std::min(arrival, tf);

      long int steps;
      checkOutput(IDAGetNumSteps(solver_, &steps), "IDAGetNumSteps");
      if (steps == 0)
        return arrival;

      RealT step;
      checkOutput(IDAGetCurrentStep(solver_, &step), "IDAGetCurrentStep");
      return step > 0 && time_ + step < arrival - timeTolerance(arrival) ? tf : arrival;
    }

    /**
     * @brief Compute the number of steps needed to reach `tf`.
     *
     * When `dt` is nonpositive, only the final time is targeted. When
     * the final interval is epsilon-sized, it is folded into the previous
     * monitor step.
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::getStepCount(RealT tf, RealT dt) const
    {
      if (dt <= 0.0)
      {
        return 1;
      }

      const RealT n_est   = (tf - t_init_) / dt;
      const RealT epsilon = std::numeric_limits<RealT>::epsilon()
                            * std::max({std::abs(t_init_), std::abs(tf), RealT(1.0)})
                            / dt;
      return static_cast<int>(std::ceil(n_est - epsilon));
    }

    /**
     * @brief Return the requested monitor target time for a one-based step.
     *
     * The final monitor target is pinned exactly to `tf` to avoid roundoff in
     * repeated time-step arithmetic.
     */
    template <class ScalarT, typename IdxT>
    typename Ida<ScalarT, IdxT>::RealT Ida<ScalarT, IdxT>::getMonitorTime(RealT tf, RealT dt_monitor, int step, int nsteps) const
    {
      return step == nsteps ? tf : std::fma((RealT) step, dt_monitor, t_init_);
    }

    /**
     * @brief Copy the current IDA solution vectors into the model and set time.
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::updateModelState(RealT t)
    {
      copyVec(yy_, model_->y());
      copyVec(yp_, model_->yp());
#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
        exchange_->update(model_->y().getData(), model_->yp().getData());
#endif
      model_->updateTime(t, 0.0);
    }

    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::getIDAConsistentICType() const
    {
      switch (consistent_ic_type_)
      {
      case IdaConsistentICType::Y:
        return IDA_Y_INIT;
      case IdaConsistentICType::YA_YDP:
        return IDA_YA_YDP_INIT;
      default:
        GridKit::Utilities::Logger::error()
            << "Invalid IDA consistent initial condition type "
            << static_cast<int>(consistent_ic_type_)
            << ".\n";
        throw SundialsException();
      }
    }

    /**
     * @brief Run the IDA solver and optionally produce monitor output every `dt_monitor`.
     *
     * When `dt_monitor` is zero, the simulation runs directly to the final
     * time. The final time is always solved and monitored.
     *
     * IDA integrates to the next output or root. For a model with history it
     * returns every accepted step instead, which the model records, and the
     * outputs within that step are interpolated. A step then also ends at each
     * arrival, so that no step passes over a recorded pulse, and at `tf`.
     *
     * The model is told a root or an arrival at once. The integration restarts
     * where it goes on, so one restart serves all that happens at `tf`,
     * including the events of the caller.
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::runSimulation(RealT tf, RealT dt_monitor, const std::optional<StepCallback> step_callback)
    {
      bool history = model_->hasHistory();
#ifdef GRIDKIT_ENABLE_MPI
      if (exchange_)
        history = exchange_->any(history);
#endif
      const int nsteps = getStepCount(tf, dt_monitor);
      const int task   = history ? IDA_ONE_STEP : IDA_NORMAL;

      // In one-step mode, count the steps between outputs here. Zero selects IDA's default.
      constexpr IdxT DEFAULT_MAX_STEPS = 500;
      const IdxT     max_steps         = max_steps_ == 0 ? DEFAULT_MAX_STEPS : max_steps_;

      int  status = IDA_SUCCESS;
      int  output = 1;
      IdxT steps  = 0; // Since the last output
      while (output <= nsteps && std::abs(tf - time_) > timeTolerance(time_))
      {
        const auto nextArrival = [&]()
        {
          auto arrival = model_->nextArrival();
#ifdef GRIDKIT_ENABLE_MPI
          if (exchange_)
          {
            arrival = exchange_->minimum(arrival);
          }
#endif
          return arrival;
        };
        RealT      arrival = history ? nextArrival() : tf;
        const bool due     = history && arrival <= time_ + timeTolerance(time_);
        const bool jump    = due && applyArrivals();
        const bool restart = root_ || jump;
        if (restart)
        {
          resume(jump);
        }
        if (history && (due || restart))
        {
          arrival = nextArrival();
        }

        // IDA takes its first step from the distance to `target`, so an arrival is only a stop time
        const RealT target = history ? tf : getMonitorTime(tf, dt_monitor, output, nsteps);
        if (history)
        {
          setStopTime(historyStop(arrival, tf));
          if (steps++ == max_steps)
          {
            checkOutput(IDA_TOO_MUCH_WORK, "IDASolve");
          }
        }
        status = IDASolve(solver_, target, &time_, yy_, yp_, task);
        if (status == IDA_ERR_FAIL && history && !suppress_alg_ && getStats().num_steps_ == previous_stats_.num_steps_)
        {
          // An algebraic variable jumps at the restart, which no step size corrects
          previous_stats_ = getStats();
          checkOutput(IDASetSuppressAlg(solver_, SUNTRUE), "IDASetSuppressAlg");
          checkOutput(IDAReInit(solver_, time_, yy_, yp_), "IDAReInit");
          status = IDASolve(solver_, target, &time_, yy_, yp_, task);
          checkOutput(IDASetSuppressAlg(solver_, suppress_alg_), "IDASetSuppressAlg");
        }
        checkOutput(status, "IDASolve");
        if (trace_steps_)
          traceStep(status, history ? arrival : std::numeric_limits<RealT>::infinity());

        bool interpolated = false;
        bool at_step      = false;
        for (; output <= nsteps; ++output)
        {
          const RealT t = getMonitorTime(tf, dt_monitor, output, nsteps);
          if (t > time_ + timeTolerance(time_))
          {
            break;
          }
          if (history && (t != time_ || interpolated))
          {
            interpolate(t);
            interpolated = t != time_;
          }
          steps = 0;
          updateModelState(t);
          at_step = t == time_ && !step_callback;
          if (model_->monitoring())
          {
            model_->printMonitoredVariables();
          }
          if (step_callback.has_value())
          {
            (*step_callback)(t);
          }
        }

        root_ = status == IDA_ROOT_RETURN;
        // Restore the accepted solution only if a monitor sample replaced it.
        if (interpolated)
        {
          interpolate(time_);
        }
        if ((history || root_) && !at_step)
        {
          updateModelState(time_);
        }
        if (history)
        {
          model_->acceptStep(time_, false);
        }
        if (root_)
        {
          const auto local = static_cast<size_t>(model_->sizeRoots());
          size_t     count = local, first = 0;
#ifdef GRIDKIT_ENABLE_MPI
          if (exchange_)
          {
            count = static_cast<size_t>(exchange_->numRoots());
            first = static_cast<size_t>(exchange_->firstRoot());
          }
#endif
          std::vector<int> crossed(count);
          checkOutput(IDAGetRootInfo(solver_, crossed.data()), "IDAGetRootInfo");
          const auto start = crossed.begin() + static_cast<std::ptrdiff_t>(first);
          model_->applyRoots({start, start + static_cast<std::ptrdiff_t>(local)});
        }
      }

      return status;
    }

    /// Run to the monitor time of a one-based step.
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::runSimulationStep(
        RealT tf, RealT dt_monitor, int step, int nsteps, const std::optional<StepCallback> callback)
    {
      return runSimulation(getMonitorTime(tf, dt_monitor, step, nsteps), 0, callback);
    }

    /// Set the solution vectors to those at `t`, within the last step
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::interpolate(RealT t)
    {
      checkOutput(IDAGetDky(solver_, t, 0, yy_), "IDAGetDky");
      checkOutput(IDAGetDky(solver_, t, 1, yp_), "IDAGetDky");
    }

    /// Scale the nonlinear test and line search together. Only commands use a
    /// global weighted L2 target. IDA tests a weighted RMS correction.
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setICTolerances(void* mem, RealT scale, std::optional<RealT> correction_tol)
    {
      constexpr RealT DEFAULT_IC_COEF = 0.0033;
      const auto      step            = std::pow(std::numeric_limits<RealT>::epsilon(), RealT{2} / 3);
      RealT           target          = DEFAULT_IC_COEF;
      if (correction_tol)
      {
        if (!std::isfinite(*correction_tol) || *correction_tol <= 0)
          throw std::invalid_argument("The event correction tolerance must be positive and finite");
        const auto length = static_cast<RealT>(N_VGetLength(yy_));
        target            = std::max(4 * step, *correction_tol / std::sqrt(length));
      }
      checkOutput(IDASetNonlinConvCoefIC(mem, target / scale), "IDASetNonlinConvCoefIC");
      checkOutput(IDASetStepToleranceIC(mem, step / scale), "IDASetStepToleranceIC");
    }

    template <class ScalarT, typename IdxT>
    bool Ida<ScalarT, IdxT>::reached(RealT target) const
    {
      return std::isfinite(time_) && std::abs(target - time_) <= timeTolerance(target);
    }

    /// Difference below which two times are equal
    template <class ScalarT, typename IdxT>
    typename Ida<ScalarT, IdxT>::RealT Ida<ScalarT, IdxT>::timeTolerance(RealT t)
    {
      constexpr RealT ULPS = 100;
      return ULPS * std::numeric_limits<RealT>::epsilon() * std::abs(t);
    }

    /**
     * @brief Delete the simulation
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::deleteSimulation()
    {
      N_VDestroy(yy_);
      N_VDestroy(yp_);
#ifdef GRIDKIT_ENABLE_MPI
      N_VDestroy(local_y_);
      N_VDestroy(local_yp_);
      local_y_ = local_yp_ = nullptr;
#endif
      N_VDestroy(tag_);
      N_VDestroy(yy0_);
      N_VDestroy(yp0_);
      SUNLinSolFree(linearSolver_);
      SUNMatDestroy(JacobianMat_);
      IDAFree(&solver_);
      SUNNonlinSolFree(newton_solver_.solver);
      return 0;
    }

    /**
     * @brief Configure quadrature
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::configureQuadrature()
    {
      if (model_->hasHistory())
      {
        throw std::logic_error("A model with history supports forward simulation only");
      }
      int retval = 0;

      // Create and initialize quadratures
      q_ = N_VNew_Serial(static_cast<sunindextype>(model_->sizeQuadrature()), context_);
      checkAllocation((void*) q_, "N_VNew_Serial");

      // Set integrand function and allocate quadrature workspace
      retval = IDAQuadInit(solver_, this->Integrand, q_);
      checkOutput(retval, "IDAQuadInit");

      // Set tolerances and error control for quadratures
      setQuadratureTolerance(solver_, quadrature_rel_tol_, quadrature_abs_tol_override_);

      // Include quadrature in error checking
      retval = IDASetQuadErrCon(solver_, SUNTRUE);
      checkOutput(retval, "IDASetQuadErrCon");

      return retval;
    }

    /**
     * @brief Initialize quadrature
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::initializeQuadrature()
    {
      int retval = 0;

      // Set all quadratures to zero
      N_VConst(0.0, q_);

      // Initialize quadratures
      retval = IDAQuadReInit(solver_, q_);
      checkOutput(retval, "IDAQuadInit");

      return retval;
    }

    /**
     * @brief Run simulation with optional quadrature output every `dt_monitor`.
     *
     * When `dt_monitor` is zero, the simulation runs directly to the final
     * time. The final time is always solved.
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::runSimulationQuadrature(RealT tf, RealT dt_monitor)
    {
      int retval = 0;
      int nsteps = getStepCount(tf, dt_monitor);

      for (int i = 1; i <= nsteps; i++)
      {
        const RealT tout = getMonitorTime(tf, dt_monitor, i, nsteps);
        RealT       tret;
        retval = IDASolve(solver_, tout, &tret, yy_, yp_, IDA_NORMAL);
        checkOutput(retval, "IDASolve");

        retval = IDAGetQuad(solver_, &tret, q_);
        checkOutput(retval, "IDAGetQuad");

        updateModelState(tret);
        if (model_->monitoring())
        {
          model_->printMonitoredVariables();
        }
      }

      updateModelState(tf);

      return retval;
    }

    /**
     * @brief Delete quadrature
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::deleteQuadrature()
    {
      IDAQuadFree(solver_);
      N_VDestroy(q_);

      return 0;
    }

    /**
     * @brief Configure adjoint
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::configureAdjoint()
    {
      if (model_->hasHistory())
      {
        throw std::logic_error("A model with history supports forward simulation only");
      }
      // Allocate adjoint vector, derivatives and quadrature
      yyB_ = N_VNew_Serial(static_cast<sunindextype>(model_->size()), context_);
      checkAllocation((void*) yyB_, "N_VNew_Serial");

      ypB_ = N_VClone(yyB_);
      checkAllocation((void*) ypB_, "N_VClone");

      qB_ = N_VNew_Serial(static_cast<sunindextype>(model_->sizeParams()), context_);
      checkAllocation((void*) qB_, "N_VNew_Serial");

      return 0;
    }

    /**
     * @brief Initialize adjoint
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::initializeAdjoint(IdxT steps)
    {
      int retval = 0;

      // Create adjoint workspace
      retval = IDAAdjInit(solver_, static_cast<long>(steps), IDA_HERMITE);
      checkOutput(retval, "IDAAdjInit");

      return retval;
    }

    /**
     * @brief Initialize backward simulation
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::initializeBackwardSimulation(RealT tf)
    {
      int retval = 0;

      model_->initializeAdjoint();

      copyVec(model_->yB(), yyB_);
      copyVec(model_->ypB(), ypB_);
      N_VConst(0.0, qB_);

      retval = IDACreateB(solver_, &backwardID_);
      checkOutput(retval, "IDACreateB");

      // IDAInitB must be called after forward simulation run.
      retval = IDAInitB(solver_, backwardID_, this->adjointResidual, tf, yyB_, ypB_);
      checkOutput(retval, "IDAInitB");

      setIDAOptions(IDAGetAdjIDABmem(solver_, backwardID_),
                    backward_time_step_,
                    backward_rel_tol_,
                    backward_abs_tol_override_,
                    backward_max_steps_,
                    backward_max_order_,
                    backward_suppress_alg_);

      retval = IDASetUserDataB(solver_, backwardID_, model_);
      checkOutput(retval, "IDASetUserDataB");

      // Allocate Jacobian matrix, if not already
      if (JacobianMatB_ == nullptr)
      {
        JacobianMatB_ = SUNDenseMatrix(static_cast<sunindextype>(model_->size()),
                                       static_cast<sunindextype>(model_->size()),
                                       context_);
        checkAllocation((void*) JacobianMatB_, "SUNDenseMatrix");
      }

      // Allocate linear solver, if not already
      if (linearSolverB_ == nullptr)
      {
        linearSolverB_ = SUNLinSol_Dense(yyB_, JacobianMatB_, context_);
        checkAllocation((void*) linearSolverB_, "SUNLinSol_Dense");
      }

      // Setup linear solver (only dense supported at this time)
      retval = IDASetLinearSolverB(solver_, backwardID_, linearSolverB_, JacobianMatB_);
      checkOutput(retval, "IDASetLinearSolverB");

      // Also reinitialize quadratures.
      retval = IDAQuadInitB(solver_, backwardID_, this->adjointIntegrand, qB_);
      checkOutput(retval, "IDAQuadInitB");

      setQuadratureTolerance(IDAGetAdjIDABmem(solver_, backwardID_), backward_quadrature_rel_tol_, backward_quadrature_abs_tol_override_);

      // Include quadratures in error control
      retval = IDASetQuadErrConB(solver_, backwardID_, SUNTRUE);
      checkOutput(retval, "IDASetQuadErrConB");

      return retval;
    }

    /**
     * @brief Configure linear solver for backward simulation
     *
     * @note This only supports dense linear solvers at the moment
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::configureLinearSolverBackward()
    {
      int retval = 0;

      // Create Jacobian matrix
      JacobianMatB_ = SUNDenseMatrix(static_cast<sunindextype>(model_->size()),
                                     static_cast<sunindextype>(model_->size()),
                                     context_);
      checkAllocation((void*) JacobianMatB_, "SUNDenseMatrix");

      // Create linear solver
      linearSolverB_ = SUNLinSol_Dense(yyB_, JacobianMatB_, context_);
      checkAllocation((void*) linearSolverB_, "SUNLinSol_Dense");

      // Attach linear solver to IDA
      retval = IDASetLinearSolverB(solver_, backwardID_, linearSolverB_, JacobianMatB_);
      checkOutput(retval, "IDASetLinearSolverB");

      return retval;
    }

    /**
     * @brief Run forward simulation for adjoint analysis with optional output every `dt_monitor`.
     *
     * When `dt_monitor` is zero, the simulation runs directly to the final
     * time. The final time is always solved.
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::runForwardSimulation(RealT tf, RealT dt_monitor)
    {
      int retval = 0;
      int ncheck;
      int nsteps = getStepCount(tf, dt_monitor);

      for (int i = 1; i <= nsteps; i++)
      {
        const RealT tout = getMonitorTime(tf, dt_monitor, i, nsteps);
        RealT       tret;
        retval = IDASolveF(solver_, tout, &tret, yy_, yp_, IDA_NORMAL, &ncheck);
        checkOutput(retval, "IDASolveF");

        retval = IDAGetQuad(solver_, &tret, q_);
        checkOutput(retval, "IDAGetQuad");

        updateModelState(tret);
        if (model_->monitoring())
        {
          model_->printMonitoredVariables();
        }
      }

      updateModelState(tf);

      return retval;
    }

    /**
     * @brief Run backward simulation
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::runBackwardSimulation(RealT t_init)
    {
      int      retval = 0;
      long int nstB;
      RealT    time;

      retval = IDASolveB(solver_, t_init, IDA_NORMAL);
      checkOutput(retval, "IDASolveB");

      IDAGetNumSteps(IDAGetAdjIDABmem(solver_, backwardID_), &nstB);
      Log::summary() << "Backward integration for adjoint analysis done (nst = " << nstB << ")\n";

      retval = IDAGetB(solver_, backwardID_, &time, yyB_, ypB_);
      checkOutput(retval, "IDAGetB");

      // Copy back into model
      copyVec(yyB_, model_->yB());
      copyVec(ypB_, model_->ypB());

      retval = IDAGetQuadB(solver_, backwardID_, &time, qB_);
      checkOutput(retval, "IDAGetQuadB");

      return retval;
    }

    /**
     * @brief Delete adjoint
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::deleteAdjoint()
    {
      IDAAdjFree(solver_);
      return 0;
    }

    /**
     * @brief Delete backward simulation
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::deleteBackwardSimulation()
    {
      N_VDestroy(yyB_);
      N_VDestroy(ypB_);
      N_VDestroy(qB_);
      SUNLinSolFree(linearSolverB_);
      SUNMatDestroy(JacobianMatB_);

      return 0;
    }

#ifdef GRIDKIT_ENABLE_MPI
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::distributedResidual(RealT t, N_Vector yy, N_Vector yp, N_Vector rr, void* data)
    {
      auto& solver   = *static_cast<Ida*>(data);
      auto& exchange = *solver.exchange_;
      auto* y        = N_VGetArrayPointer(yy);
      auto* rate     = N_VGetArrayPointer(yp);
      auto* f        = N_VGetArrayPointer(rr);
      exchange.beginGather(y, rate);
      solver.model_->updateTime(t, 0.);
      const auto count  = exchange.ghosts();
      const int  status = solver.view_->evaluateResidualAt({y, exchange.y_ghost.data(), count}, {rate, exchange.yp_ghost.data(), count}, {f, exchange.f_ghost.data(), count}, [&exchange]
                                                          { exchange.finishGather(); });
      return exchange.sum(f, status);
    }

    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::distributedJacobian(RealT t, N_Vector yy, N_Vector yp, N_Vector, RealT cj, void* data)
    {
      auto& solver   = *static_cast<Ida*>(data);
      auto& exchange = *solver.exchange_;
      auto* y        = N_VGetArrayPointer(yy);
      auto* rate     = N_VGetArrayPointer(yp);
      exchange.gather(y, rate);
      solver.model_->updateTime(t, cj);
      const auto count  = exchange.ghosts();
      auto*      values = solver.model_->getCsrJacobian()->getValues();
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
      const double start = MPI_Wtime();
#endif
      const int status = solver.view_->evaluateJacobianAt({y, exchange.y_ghost.data(), count}, {rate, exchange.yp_ghost.data(), count}, values);
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
      solver.jacobian_seconds_ += MPI_Wtime() - start;
#endif
      return exchange.status(status);
    }

    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::distributedProduct(RealT, N_Vector, N_Vector, N_Vector, N_Vector v, N_Vector jv, RealT, void* data, N_Vector, N_Vector)
    {
      auto& solver   = *static_cast<Ida*>(data);
      auto& exchange = *solver.exchange_;
      auto* matrix   = solver.model_->getCsrJacobian();
      auto* input    = N_VGetArrayPointer(v);
      auto* output   = N_VGetArrayPointer(jv);
      exchange.gather(input);
      const GridKit::Model::TrialVector<ScalarT> x{input, exchange.y_ghost.data(), exchange.ghosts()};
      const GridKit::Model::TrialVector<ScalarT> y{output, exchange.f_ghost.data(), exchange.ghosts()};
      const auto*                                rows   = matrix->getRowData();
      const auto*                                cols   = matrix->getColData();
      const auto*                                values = matrix->getValues();
      for (IdxT i = 0; i < matrix->getNumRows(); ++i)
      {
        RealT sum = 0;
        for (IdxT j = rows[i]; j < rows[i + 1]; ++j)
          sum += values[j] * x[static_cast<size_t>(cols[j])];
        y[static_cast<size_t>(i)] = sum;
      }
      exchange.sum(output);
      return 0;
    }

    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::distributedRoots(RealT, N_Vector yy, N_Vector, RealT* roots, void* data)
    {
      auto&       solver   = *static_cast<Ida*>(data);
      auto&       exchange = *solver.exchange_;
      const auto* y        = N_VGetArrayPointer(yy);
      if (exchange.rootsNeedGhosts())
      {
        exchange.gather(y);
      }
      const int status = solver.view_->evaluateRootsAt({y, exchange.y_ghost.data(), exchange.ghosts()}, roots + exchange.firstRoot());
      exchange.collectRoots(roots);
      return exchange.status(status);
    }
#endif

    /// The values of the model that stop the integration when they cross zero
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::Roots(RealT, N_Vector yy, N_Vector, RealT* roots, void* user_data)
    {
      auto* model = static_cast<GridKit::Model::Evaluator<ScalarT, IdxT>*>(user_data);
      return model->evaluateRoots(N_VGetArrayPointer(yy), roots);
    }

    /**
     * @brief Residual evaluation
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::Residual(RealT tres, N_Vector yy, N_Vector yp, N_Vector rr, void* user_data)
    {
      GridKit::Model::Evaluator<ScalarT, IdxT>* model = static_cast<GridKit::Model::Evaluator<ScalarT, IdxT>*>(user_data);

      if (auto* view = dynamic_cast<GridKit::Model::EvaluationView<ScalarT>*>(model))
      {
        model->updateTime(tres, 0.0);
        return view->evaluateResidualAt(N_VGetArrayPointer(yy), N_VGetArrayPointer(yp), N_VGetArrayPointer(rr));
      }

      copyVec(yy, model->y());
      copyVec(yp, model->yp());
      model->updateTime(tres, 0.0);

      if (const int status = model->evaluateResidual())
      {
        return status;
      }
      copyVec(model->getResidual(), rr);

      return 0;
    }

    /// IDA normally differences dense residuals with a step no smaller than the
    /// inverse error weight. Fixed steps deliberately inflate that bound by 1e100.
    /// Use the state scale instead, with IDA's scratch vectors for the trial.
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::fixedStepJacobian(RealT t, RealT cj, N_Vector y, N_Vector yp, N_Vector residual, SUNMatrix J, void* data, N_Vector trial, N_Vector rate, N_Vector result)
    {
      N_VScale(1, y, trial);
      N_VScale(1, yp, rate);
      auto*       x       = N_VGetArrayPointer(trial);
      auto*       dx      = N_VGetArrayPointer(rate);
      const auto* f       = N_VGetArrayPointer(residual);
      const auto* shifted = N_VGetArrayPointer(result);
      const auto  n       = SUNDenseMatrix_Rows(J);
      const auto  eps     = std::sqrt(std::numeric_limits<RealT>::epsilon());
      for (sunindextype j = 0; j < n; ++j)
      {
        const RealT value = x[j], derivative = dx[j];
        const auto  scale  = std::max({RealT{1}, std::abs(value), cj == 0 ? RealT{0} : std::abs(derivative / cj)});
        x[j]              += std::copysign(eps * scale, derivative);
        const RealT delta  = x[j] - value;
        dx[j]             += cj * delta;
        if (const int status = Residual(t, trial, rate, result, data))
          return status;
        x[j]         = value;
        dx[j]        = derivative;
        auto* column = SUNDenseMatrix_Column(J, j);
        for (sunindextype i = 0; i < n; ++i)
          column[i] = (shifted[i] - f[i]) / delta;
      }
      return 0;
    }

    /**
     * @brief Jacobian evaluation
     *
     * @note The model Jacobian is stored in CSR format.
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::Jac(RealT t, RealT cj, N_Vector yy, N_Vector yp, N_Vector, SUNMatrix J, void* user_data, N_Vector, N_Vector, N_Vector)
    {
      GridKit::Model::Evaluator<ScalarT, IdxT>* model = static_cast<GridKit::Model::Evaluator<ScalarT, IdxT>*>(user_data);

      if (auto* view = dynamic_cast<GridKit::Model::EvaluationView<ScalarT>*>(model))
      {
        model->updateTime(t, cj);
        return view->evaluateJacobianAt(N_VGetArrayPointer(yy), N_VGetArrayPointer(yp), SUNMatGetID(J) == SUNMATRIX_CUSTOM ? model->getCsrJacobian()->getValues() : SUNSparseMatrix_Data(J));
      }

      copyVec(yy, model->y());
      copyVec(yp, model->yp());
      model->updateTime(t, cj);

      if (const int status = model->evaluateJacobian())
      {
        return status;
      }

      using CsrMatrixT = GridKit::LinearAlgebra::CsrMatrix<RealT, IdxT>;
      CsrMatrixT* Jac  = model->getCsrJacobian();

      SUNMatZero(J);

      sunindextype* sun_row_ptrs = SUNSparseMatrix_IndexPointers(J);
      sunindextype* sun_cols     = SUNSparseMatrix_IndexValues(J);
      RealT*        sun_vals     = SUNSparseMatrix_Data(J);

      IdxT n   = Jac->getNumRows();
      IdxT nnz = Jac->getNnz();

      // Get reference to the jacobian entries
      IdxT*  row_ptrs = Jac->getRowData();
      IdxT*  cols     = Jac->getColData();
      RealT* vals     = Jac->getValues();

      // Copy data from model jac to sundials
      std::copy(row_ptrs, row_ptrs + n + 1, sun_row_ptrs);
      std::copy(cols, cols + nnz, sun_cols);
      std::copy(vals, vals + nnz, sun_vals);

      return 0;
    }

    /**
     * @brief Integrand evaluation
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::Integrand(RealT tt, N_Vector yy, N_Vector yp, N_Vector rhsQ, void* user_data)
    {
      GridKit::Model::Evaluator<ScalarT, IdxT>* model = static_cast<GridKit::Model::Evaluator<ScalarT, IdxT>*>(user_data);

      copyVec(yy, model->y());
      copyVec(yp, model->yp());
      model->updateTime(tt, 0.0);

      model->evaluateIntegrand();
      copyVec(model->getIntegrand(), rhsQ);

      return 0;
    }

    /**
     * @brief Adjoint residual evaluation
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::adjointResidual(RealT tt, N_Vector yy, N_Vector yp, N_Vector yyB, N_Vector ypB, N_Vector rrB, void* user_data)
    {
      GridKit::Model::Evaluator<ScalarT, IdxT>* model = static_cast<GridKit::Model::Evaluator<ScalarT, IdxT>*>(user_data);

      copyVec(yy, model->y());
      copyVec(yp, model->yp());
      copyVec(yyB, model->yB());
      copyVec(ypB, model->ypB());
      model->updateTime(tt, 0.0);

      model->evaluateAdjointResidual();
      copyVec(model->getAdjointResidual(), rrB);

      return 0;
    }

    /**
     * @brief Adjoint integrand evaluation
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::adjointIntegrand(RealT tt, N_Vector yy, N_Vector yp, N_Vector yyB, N_Vector ypB, N_Vector rhsQB, void* user_data)
    {
      GridKit::Model::Evaluator<ScalarT, IdxT>* model = static_cast<GridKit::Model::Evaluator<ScalarT, IdxT>*>(user_data);

      copyVec(yy, model->y());
      copyVec(yp, model->yp());
      copyVec(yyB, model->yB());
      copyVec(ypB, model->ypB());
      model->updateTime(tt, 0.0);

      model->evaluateAdjointIntegrand();
      copyVec(model->getAdjointIntegrand(), rhsQB);

      return 0;
    }

    /**
     * @brief Copy SUNDIALS N_Vector to Vector
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::copyVec(const N_Vector x, VectorT& y)
    {
      const auto xsize  = static_cast<size_t>(N_VGetLocalLength(x));
      const auto ysize  = static_cast<size_t>(y.getSize());
      const auto offset = N_VGetVectorID(x) == SUNDIALS_NVEC_MPIPLUSX && ysize >= xsize ? ysize - xsize : 0;
      if (xsize + offset != ysize)
      {
        GridKit::Utilities::Logger::error() << "N_Vector size (" << xsize << ") does not match vector size (" << y.getSize() << ").\n";
        throw SundialsException();
      }

      const ScalarT* xdata = N_VGetArrayPointer(x);
      if (xdata != y.getData() + offset)
      {
        std::copy_n(xdata, xsize, y.getData() + offset);
      }
      y.setDataUpdated();
    }

    /**
     * @brief Copy Vector to SUNDIALS N_Vector
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::copyVec(const VectorT& x, N_Vector y)
    {
      const auto ysize  = static_cast<size_t>(N_VGetLocalLength(y));
      const auto xsize  = static_cast<size_t>(x.getSize());
      const auto offset = N_VGetVectorID(y) == SUNDIALS_NVEC_MPIPLUSX && xsize >= ysize ? xsize - ysize : 0;
      if (xsize != ysize + offset)
      {
        GridKit::Utilities::Logger::error() << "vector size (" << x.getSize() << ") does not match N_Vector size (" << ysize << ").\n";
        throw SundialsException();
      }

      const auto* xdata = x.getData() + offset;
      auto*       ydata = N_VGetArrayPointer(y);
      if (xdata != ydata)
      {
        std::copy_n(xdata, ysize, ydata);
      }
    }

    /**
     * @brief Copy std::vector to SUNDIALS N_Vector
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::copyVec(const std::vector<bool>& x, N_Vector y)
    {
      const auto ysize  = static_cast<size_t>(N_VGetLocalLength(y));
      const auto offset = N_VGetVectorID(y) == SUNDIALS_NVEC_MPIPLUSX && x.size() >= ysize ? x.size() - ysize : 0;
      if (x.size() != ysize + offset)
      {
        GridKit::Utilities::Logger::error() << "std::vector size (" << x.size() << ") does not match N_Vector size ("
                                            << ysize << ").\n";
        throw SundialsException();
      }

      ScalarT* ydata = N_VGetArrayPointer(y);
      std::copy(x.cbegin() + static_cast<std::ptrdiff_t>(offset), x.cend(), ydata);
    }

    /**
     * @brief Print output
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::printOutput(RealT t) const
    {
      RealT* yval  = N_VGetArrayPointer(yy_);
      RealT* ypval = N_VGetArrayPointer(yp_);

      std::cout << std::setprecision(5) << std::setw(7) << t << " ";
      for (IdxT i = 0; i < static_cast<IdxT>(N_VGetLocalLength(yy_)); ++i)
      {
        std::cout << yval[i] << " ";
      }
      for (IdxT i = 0; i < static_cast<IdxT>(N_VGetLocalLength(yy_)); ++i)
      {
        std::cout << ypval[i] << " ";
      }
      std::cout << "\n";
    }

    /**
     * @brief Special print
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::printSpecial(RealT t, N_Vector y) const
    {
      RealT* yval = N_VGetArrayPointer(y);
      IdxT   N    = static_cast<IdxT>(N_VGetLocalLength(y));
      std::cout << "{";
      std::cout << std::setprecision(5) << std::setw(7) << t;
      for (IdxT i = 0; i < N; ++i)
      {
        std::cout << ", " << yval[i];
      }
      std::cout << "},\n";
    }

    /// Local queries only. The application enables these on rank zero.
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::traceStep(int status, RealT arrival) const
    {
      RealT last, next;
      int   order;
      checkOutput(IDAGetLastStep(solver_, &last), "IDAGetLastStep");
      checkOutput(IDAGetCurrentStep(solver_, &next), "IDAGetCurrentStep");
      checkOutput(IDAGetLastOrder(solver_, &order), "IDAGetLastOrder");
      const auto stats  = getStats();
      const auto reason = status == IDA_ROOT_RETURN ? "root" : status == IDA_TSTOP_RETURN ? "stop"
                                                                                          : "success";
      GridKit::Utilities::Logger::summary()
          << std::format("IDA t={:.17g} steps={} h={:.17g} next_h={:.17g} order={} arrival={:.17g} stop={:.17g} result={} errors={}\n",
                         time_,
                         stats.num_steps_,
                         last,
                         next,
                         order,
                         arrival,
                         newton_solver_.stop_time,
                         reason,
                         stats.num_error_test_fails_);
    }

    /**
     * @brief Print final stats
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::printFinalStats() const
    {
      int retval = IDAPrintAllStats(solver_, stdout, SUN_OUTPUTFORMAT_TABLE);
      checkOutput(retval, "IDAPrintAllStats");
    }

    /**
     * @brief Accumulate another stats object into this one, allowing for stats to be kept
     *        across multiple simulations with IDA
     */
    IdaStats& IdaStats::operator+=(const IdaStats& other)
    {
      num_steps_                       += other.num_steps_;
      num_residual_evals_              += other.num_residual_evals_;
      num_linear_decompositions_       += other.num_linear_decompositions_;
      num_error_test_fails_            += other.num_error_test_fails_;
      num_nonlinear_iters_             += other.num_nonlinear_iters_;
      num_nonlinear_convergence_fails_ += other.num_nonlinear_convergence_fails_;

      return *this;
    }

    /**
     * @brief Generate a string containing all of the stats in a formatted report.
     *        All columns are aligned. To change the width of a column,
     *        modify `label_width` or `stat_width`.
     */
    std::string IdaStats::report() const
    {
      int               label_width = 30;
      int               stat_width  = 12;
      std::stringstream out;

      out << std::setw(label_width) << "Steps" << " : " << std::setw(stat_width) << num_steps_ << '\n'
          << std::setw(label_width) << "Residual evals" << " : " << std::setw(stat_width) << num_residual_evals_ << '\n'
          << std::setw(label_width) << "Linear decompositions" << " : " << std::setw(stat_width) << num_linear_decompositions_ << '\n'
          << std::setw(label_width) << "Error test failures" << " : " << std::setw(stat_width) << num_error_test_fails_ << '\n'
          << std::setw(label_width) << "Nonlinear iterations" << " : " << std::setw(stat_width) << num_nonlinear_iters_ << '\n'
          << std::setw(label_width) << "Nonlinear convergence failures" << " : " << std::setw(stat_width) << num_nonlinear_convergence_fails_;

      return out.str();
    }

    /**
     * @brief Construct and return an `IdaStats` object containing the statistics of the current IDA workspace.
     *        Several statistics returned by IDA are ignored because they are about the current state of IDA,
     *        rather than about the simulation at large.
     */
    template <class ScalarT, typename IdxT>
    IdaStats Ida<ScalarT, IdxT>::getStats() const
    {
      IdaStats stats;

      // Dummies for ignoring stats
      int         dummy;
      sunrealtype dummy2;

      int retval = IDAGetIntegratorStats(solver_,
                                         &stats.num_steps_,
                                         &stats.num_residual_evals_,
                                         &stats.num_linear_decompositions_,
                                         &stats.num_error_test_fails_,
                                         &dummy,
                                         &dummy,
                                         &dummy2,
                                         &dummy2,
                                         &dummy2,
                                         &dummy2);
      checkOutput(retval, "IDAGetIntegratorStats");

      retval = IDAGetNonlinSolvStats(solver_, &stats.num_nonlinear_iters_, &stats.num_nonlinear_convergence_fails_);
      checkOutput(retval, "IDAGetNonlinSolvStats");

      stats += previous_stats_;

      return stats;
    }

    /**
     * @brief Check SUNDIALS allocation
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::checkAllocation(void* v, const char* functionName)
    {
      if (v == NULL)
      {
        GridKit::Utilities::Logger::error() << "Function " << functionName << " failed -- returned NULL pointer!\n";
        throw SundialsException();
      }
    }

    /**
     * @brief Check SUNDIALS output
     *
     * @tparam ScalarT
     * @tparam IdxT
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::checkOutput(int retval, const char* functionName)
    {
      if (retval < 0)
      {
        char* msg = IDAGetReturnFlagName(retval);
        GridKit::Utilities::Logger::error() << "Function " << functionName << " failed with flag " << msg << "!\n";
        std::free(msg);
        throw SundialsException();
      }
    }

    /**
     * @brief Set fixed step size and tolerances for the nonlinear solver
     *
     * @param time_step The fixed step size to use or 0 for adaptive
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setFixedStep(ScalarT time_step)
    {
      time_step_ = time_step;
    }

    /**
     * @brief Set fixed step size and tolerances for the nonlinear solver for
     *        the backward simulation
     *
     * @param time_step The fixed step size to use or 0 for adaptive
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setBackwardFixedStep(ScalarT time_step)
    {
      backward_time_step_ = time_step;
    }

    /**
     * @brief Set the relative tolerance and optionally override the absolute
     *        tolerance
     *
     * @param rel_tol The relative tolerance to use
     * @param abs_tol_override If positive, this value will be used as the
     *        absolute tolerance rather than the model's default absolute
     *        tolerance
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setTolerance(ScalarT rel_tol,
                                          ScalarT abs_tol_override)
    {
      rel_tol_          = rel_tol;
      abs_tol_override_ = abs_tol_override;
    }

    /**
     * @brief Set the relative tolerance and optionally override the absolute
     *        tolerance for the backward simulation
     *
     * @param rel_tol The relative tolerance to use
     * @param abs_tol_override If positive, this value will be used as the
     *        absolute tolerance rather than the model's default absolute
     *        tolerance
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setBackwardTolerance(ScalarT rel_tol,
                                                  ScalarT abs_tol_override)
    {
      backward_rel_tol_          = rel_tol;
      backward_abs_tol_override_ = abs_tol_override;
    }

    /**
     * @brief Set the quadrature relative tolerance and optionally override the
     *        absolute tolerance
     *
     * @param rel_tol The relative tolerance to use
     * @param abs_tol_override If positive, this value will be used as the
     *        absolute tolerance rather than the model's default absolute
     *        tolerance
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setQuadratureTolerance(ScalarT rel_tol,
                                                    ScalarT abs_tol_override)
    {
      quadrature_rel_tol_          = rel_tol;
      quadrature_abs_tol_override_ = abs_tol_override;
    }

    /**
     * @brief Set the quadrature relative tolerance and optionally override the
     *        absolute tolerance for the backward simulation
     *
     * @param rel_tol The relative tolerance to use
     * @param abs_tol_override If positive, this value will be used as the
     *        absolute tolerance rather than the model's default absolute
     *        tolerance
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setBackwardQuadratureTolerance(ScalarT rel_tol,
                                                            ScalarT abs_tol_override)
    {
      backward_quadrature_rel_tol_          = rel_tol;
      backward_quadrature_abs_tol_override_ = abs_tol_override;
    }

    /**
     * @brief Set whether IDA suppresses local error tests on algebraic variables
     *
     * @param suppress If true, algebraic variables are excluded from IDA's
     *        local error test
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setSuppressAlgebraicErrors(bool suppress)
    {
      suppress_alg_ = suppress;
    }

    /// Relative change of the BDF coefficient at which IDA refreshes the Newton matrix
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setJacobianUpdateThreshold(RealT threshold)
    {
      checkOutput(IDASetDeltaCjLSetup(solver_, threshold), "IDASetDeltaCjLSetup");
    }

    /**
     * @brief Set whether IDA suppresses local error tests on algebraic
     *        variables for the backward simulation
     *
     * @param suppress If true, algebraic variables are excluded from IDA's
     *        local error test
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setBackwardSuppressAlgebraicErrors(bool suppress)
    {
      backward_suppress_alg_ = suppress;
    }

    /**
     * @brief Set the IDA consistent-initial-condition calculation type
     *
     * @param consistent_ic_type IDA consistent initial condition type.
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setConsistentICType(IdaConsistentICType consistent_ic_type)
    {
      consistent_ic_type_ = consistent_ic_type;
    }

    /**
     * @brief Set the maximum number of steps
     *
     * @param max_steps The maximum number of steps
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setMaxSteps(IdxT max_steps)
    {
      max_steps_ = max_steps;
    }

    /**
     * @brief Set the maximum number of steps for the backward simulation
     *
     * @param max_steps The maximum number of steps
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setBackwardMaxSteps(IdxT max_steps)
    {
      backward_max_steps_ = max_steps;
    }

    /**
     * @brief Set the maximum integration method order
     *
     * @param max_order The maximum integration method order
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setMaxOrder(int max_order)
    {
      max_order_ = max_order;
    }

    /**
     * @brief Set the maximum integration method order for the backward simulation
     *
     * @param max_order The maximum integration method order
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setBackwardMaxOrder(int max_order)
    {
      backward_max_order_ = max_order;
    }

    /**
     * @brief A helper function to set common IDA options
     *
     * @param mem The IDA memory (either forward or backward)
     * @param time_step The fixed step size to use
     * @param rel_tol The relative tolerance to use for the nonlinear solver
     * @param abs_tol_override If positive, this value will be used as the
     *        absolute tolerance for the nonlinear solver rather than the
     *        model's default absolute tolerance
     * @param max_steps The maximum number of steps
     * @param max_order The maximum integration method order
     * @param suppress_alg If true, algebraic variables are excluded from IDA's
     *        local error test
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setIDAOptions(void*   mem,
                                           ScalarT time_step,
                                           ScalarT rel_tol,
                                           ScalarT abs_tol_override,
                                           IdxT    max_steps,
                                           int     max_order,
                                           bool    suppress_alg)
    {
      int retval = 0;
      retval     = IDASetMinStep(mem, time_step);
      checkOutput(retval, "IDASetMinStep");
      retval = IDASetMaxStep(mem, time_step);
      checkOutput(retval, "IDASetMaxStep");
      retval = IDASetMaxNumSteps(mem, static_cast<long int>(max_steps));
      checkOutput(retval, "IDASetMaxNumSteps");
      retval = IDASetMaxOrd(mem, time_step == 0 ? max_order : std::min(max_order, 2));
      checkOutput(retval, "IDASetMaxOrd");
      retval = IDASetSuppressAlg(mem, suppress_alg ? SUNTRUE : SUNFALSE);
      checkOutput(retval, "IDASetSuppressAlg");

      if (time_step == 0)
      {
        setTolerance(mem, rel_tol, abs_tol_override);
      }
      else
      {
        /* Enable more nonlinear iterations because a failed nonlinear solve
         * causes a failed integration with fixed steps */
        static constexpr int FIXED_STEP_NONLIN_ITRS = 16;
        retval                                      = IDASetMaxNonlinIters(mem, FIXED_STEP_NONLIN_ITRS);
        checkOutput(retval, "IDASetMaxNonlinIters");

        // Set a large tolerance so the error test will never fail
        setTolerance(mem, rel_tol, abs_tol_override, FIXED_STEP_TOL_FAC);

        /* We want the nonlinear solver tolerance to be ~rel_tol, but the with
         * the large tolerances set above, we need to choose this tolerance to
         * "undo" the fac scaling. */
        retval = IDASetNonlinConvCoef(mem, 1 / FIXED_STEP_TOL_FAC);
        checkOutput(retval, "IDASetNonlinConvCoef");

        setICTolerances(mem, FIXED_STEP_TOL_FAC);
      }
    }

    /**
     * @brief A helper function to set the relative tolerance and optionally
     *        override the absolute tolerance
     *
     * @param mem The IDA memory (either forward or backward)
     * @param rel_tol The relative tolerance to use
     * @param abs_tol_override If positive, this value will be used as the
     *        absolute tolerance rather than the model's default absolute
     *        tolerance
     * @param tol_fac A factor to apply to the relative and absolute tolerances
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setTolerance(void*   mem,
                                          ScalarT rel_tol,
                                          ScalarT abs_tol_override,
                                          ScalarT tol_fac)
    {
      int retval = 0;

      if (abs_tol_override > 0)
      {
        // Scalar tolerances bypass the model's per-variable setup. History uses the unscaled tolerances.
        model_->setHistoryTolerance(rel_tol, abs_tol_override);
        retval = IDASStolerances(mem, tol_fac * rel_tol, tol_fac * abs_tol_override);
        checkOutput(retval, "IDASStolerances");
        return;
      }

      N_Vector abs_tol_vec = N_VClone(yy_);
      checkAllocation((void*) abs_tol_vec, "N_VClone");
      model_->setAbsoluteTolerance(rel_tol);
      copyVec(model_->absoluteTolerance(), abs_tol_vec);
      N_VScale(tol_fac, abs_tol_vec, abs_tol_vec);

      retval = IDASVtolerances(mem, tol_fac * rel_tol, abs_tol_vec);
      checkOutput(retval, "IDASVtolerances");

      N_VDestroy(abs_tol_vec);
    }

    /**
     * @brief A helper function to set the quadrature relative tolerance and
     *        optionally override the absolute tolerance
     *
     * @param mem The IDA memory (either forward or backward)
     * @param rel_tol The relative tolerance to use
     * @param abs_tol_override If positive, this value will be used as the
     *        absolute tolerance rather than the model's default absolute
     *        tolerance
     * @param abs_tol_fac A factor to apply to the absolute tolerance if not
     *        overridden
     * @tparam ScalarT Scalar data type
     * @tparam IdxT Index data type
     */
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::setQuadratureTolerance(void*   mem,
                                                    ScalarT rel_tol,
                                                    ScalarT abs_tol_override)
    {
      int retval = 0;

      if (abs_tol_override > 0)
      {
        retval = IDAQuadSStolerances(mem, rel_tol, abs_tol_override);
        checkOutput(retval, "IDAQuadSStolerances");
        return;
      }

      N_Vector abs_tol_vec = N_VClone(yy_);
      checkAllocation((void*) abs_tol_vec, "N_VClone");
      model_->setAbsoluteTolerance(rel_tol);
      copyVec(model_->absoluteTolerance(), abs_tol_vec);

      retval = IDAQuadSVtolerances(mem, rel_tol, abs_tol_vec);
      checkOutput(retval, "IDAQuadSVtolerances");

      N_VDestroy(abs_tol_vec);
    }

    // Compiler will prevent building modules with data type incompatible with sunrealtype
    template class Ida<sunrealtype, long int>;
    template class Ida<sunrealtype, int>;
    template class Ida<sunrealtype, size_t>;

  } // namespace Sundials
} // namespace AnalysisManager
