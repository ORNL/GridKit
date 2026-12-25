
#include "Ida.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

#include <idas/idas.h>
#include <idas/idas_ls.h>
#include <sunnonlinsol/sunnonlinsol_newton.h>

#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace AnalysisManager
{

  namespace Sundials
  {

    template <class ScalarT, typename IdxT>
    Ida<ScalarT, IdxT>::Ida(GridKit::Model::Evaluator<ScalarT, IdxT>* model)
      : DynamicSolver<ScalarT, IdxT>(model)
    {
      int retval = 0;

      // Create the SUNDIALS context that all SUNDIALS objects require
      retval = SUNContext_Create(SUN_COMM_NULL, &context_);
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

    /**
     * @brief Newton solve that refreshes its matrix before the matrix is too old to converge.
     *
     * IDA refreshes the Newton matrix when the step size changes or after an
     * iteration fails. A matrix that varies in time, as that of a rotating
     * machine in phase coordinates, then fails at about the same age every
     * time, and each failure costs the iterations before it. The matrix is
     * therefore refreshed once it reaches `matrix_life`. That life starts at
     * the age of the first matrix that fails, shrinks when a matrix fails
     * before reaching it, and grows when a refresh is followed by convergence,
     * so it follows the age at which matrices fail.
     *
     * The step that ends on the stop time is also solved with a current matrix.
     * A restart begins from that state, and the error a kept matrix leaves in
     * its algebraic values is one a restart cannot absorb.
     *
     * @param[in] setup Whether IDA asks for a refresh.
     * @param[in] mem IDA memory.
     * @return The status of the Newton solve.
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::NewtonSolver::solve(SUNNonlinearSolver solver, N_Vector y0, N_Vector y, N_Vector weights, sunrealtype tol, sunbooleantype setup, void* mem)
    {
      // A refresh costs several failed iterations, so the life shrinks faster than it grows
      static constexpr sunrealtype SHRINK = 0.9;
      static constexpr sunrealtype GROWTH = 1.02;

      // The distance from the stop time within which IDA takes a step to have reached it
      static constexpr sunrealtype STOP_ROUNDOFF = 100 * std::numeric_limits<sunrealtype>::epsilon();

      auto& newton = *static_cast<NewtonSolver*>(static_cast<SUNNonlinearSolverContent_Newton>(solver->content)->ctest_data);

      sunrealtype time;
      sunrealtype step;
      long int    fails_before;
      long int    fails_after;
      if (IDAGetCurrentTime(mem, &time) != IDA_SUCCESS || IDAGetCurrentStep(mem, &step) != IDA_SUCCESS || SUNNonlinSolGetNumConvFails(solver, &fails_before) != SUN_SUCCESS)
      {
        return SUN_ERR_OP_FAIL;
      }

      const sunrealtype age     = time - newton.matrix_time;
      const bool        aged    = !setup && age >= newton.matrix_life;
      const bool        landing = std::abs(time - newton.stop_time) <= STOP_ROUNDOFF * (std::abs(time) + std::abs(step));
      if (aged || landing)
      {
        setup = SUNTRUE;
      }

      const int status = SUNNonlinSolSolve_Newton(solver, y0, y, weights, tol, setup, mem);
      if (SUNNonlinSolGetNumConvFails(solver, &fails_after) != SUN_SUCCESS)
      {
        return SUN_ERR_OP_FAIL;
      }

      // A matrix that is kept and fails is refreshed by the solve
      const bool failed = fails_after > fails_before;
      if (failed && !setup)
      {
        if (std::isfinite(newton.matrix_life))
        {
          newton.matrix_life *= SHRINK;
        }
        else
        {
          newton.matrix_life = age;
        }
      }
      if (aged && !failed)
      {
        newton.matrix_life *= GROWTH;
      }
      if (failed || setup)
      {
        newton.matrix_time = time;
      }
      return status;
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

      has_history_ = model_->hasHistory();

      // Allocate solution vectors
      yy_ = N_VNew_Serial(static_cast<sunindextype>(model_->size()), context_);
      checkAllocation((void*) yy_, "N_VNew_Serial");
      yp_ = N_VClone(yy_);
      checkAllocation((void*) yp_, "N_VClone");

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
      retval = IDAInit(solver_, this->Residual, t0, yy_, yp_);
      checkOutput(retval, "IDAInit");

      // Set pointer to model data
      retval = IDASetUserData(solver_, model_);
      checkOutput(retval, "IDASetUserData");

      // Tag differential variables
      tag_ = N_VClone(yy_);
      checkAllocation((void*) tag_, "N_VClone");
      model_->tagDifferentiable();
      copyVec(model_->tag(), tag_);

      retval = IDASetId(solver_, tag_);
      checkOutput(retval, "IDASetId");

      setIDAOptions(solver_, time_step_, rel_tol_, abs_tol_override_, max_steps_, max_order_, suppress_alg_);

      // Without the algebraic variables in the error test, the Newton iteration alone bounds their error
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

      sunindextype n   = static_cast<sunindextype>(model_->size());
      sunindextype nnz = static_cast<sunindextype>(model_->getCsrJacobian()->getNnz());

      JacobianMat_ = SUNSparseMatrix(n,
                                     n,
                                     nnz,
                                     CSR_MAT,
                                     context_);
      checkAllocation((void*) JacobianMat_, "SUNSparseMatrix");

      linearSolver_ = SUNLinSol_KLU(yy_, JacobianMat_, context_);
      checkAllocation((void*) linearSolver_, "SUNLinSol_KLU");

      // Set the ordering in KLU to approximate minimum degree (AMD) approach.
      retval = SUNLinSol_KLUSetOrdering(linearSolver_, 0);
      checkOutput(retval, "SUNLinSol_KLUSetOrdering");

      retval = IDASetLinearSolver(solver_, linearSolver_, JacobianMat_);
      checkOutput(retval, "IDASetLinearSolver");

      retval = IDASetJacFn(solver_, this->Jac);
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
      if (has_history_ && t0 != 0)
      {
        throw std::invalid_argument("A model with delays starts at time zero");
      }
      previous_stats_ = {};
      t_init_         = t0;
      return restart(t0, findConsistent);
    }

    /// Resume from the current model values after a group of events.
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::restartSimulation(RealT t0, bool findConsistent)
    {
      copyVec(model_->y(), yy_);
      copyVec(model_->yp(), yp_);
      if (has_history_)
      {
        if (t0 != time_)
        {
          throw std::invalid_argument("A model with delays restarts at the last accepted time");
        }
        previous_stats_ = getStats();
        if (model_->nextArrival() <= t0 + arrivalTolerance(t0))
        {
          findConsistent |= model_->applyArrival(t0);
        }
      }
      t_init_    = t0;
      RealT step = 0;
      if (!findConsistent)
      {
        checkOutput(IDAGetLastStep(solver_, &step), "IDAGetLastStep");
      }
      return restart(t0, findConsistent, step);
    }

    /**
     * @brief Restart the integration at `t0` from the solution vectors.
     *
     * The monitor output times keep their origin, so a restart within a
     * simulation does not move them.
     *
     * @param[in] t0 Time of the restart.
     * @param[in] findConsistent Whether IDA computes consistent initial conditions.
     * @param[in] first_step First step of the integration, or 0 for the one IDA chooses.
     * @return The status of the last IDA call.
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::restart(RealT t0, bool findConsistent, RealT first_step)
    {
      int retval = 0;

      time_ = t0;

      // Need to reinitialize IDA to set to get correct initial conditions
      retval = IDAReInit(solver_, t0, yy_, yp_);
      checkOutput(retval, "IDAReInit");

      retval = IDASetInitStep(solver_, first_step);
      checkOutput(retval, "IDASetInitStep");

      // The roots of the model may change between restarts
      retval = IDARootInit(solver_, static_cast<int>(model_->sizeRoots()), Roots);
      checkOutput(retval, "IDARootInit");

      // Find a consistent set of initial conditions for DAE
      if (findConsistent)
      {
        const int consistentICType = getIDAConsistentICType();
        retval                     = IDACalcIC(solver_, consistentICType, t0 + 0.1);
        checkOutput(retval, "IDACalcIC");

        retval = IDAGetConsistentIC(solver_, yy_, yp_);
        checkOutput(retval, "IDAGetConsistentIC");

        copyVec(yy_, model_->y());
        copyVec(yp_, model_->yp());
      }

      if (has_history_ && (findConsistent || t0 > 0))
      {
        updateModelState(t0);
        model_->acceptStep(t0, true);
      }

      if (model_->monitoring())
      {
        updateModelState(t0);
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
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::runSimulation(RealT tf, RealT dt_monitor, const std::optional<StepCallback> step_callback)
    {
      int retval = 0;
      int nsteps = getStepCount(tf, dt_monitor);
      if (has_history_)
      {
        return runWithHistory(tf, dt_monitor, nsteps, step_callback);
      }

      for (int i = 1; i <= nsteps; i++)
      {
        retval = runSimulationStep(tf, dt_monitor, i, nsteps, step_callback);

        // The model is told the roots that stopped the integration
        while (retval == IDA_ROOT_RETURN)
        {
          std::vector<int> found(static_cast<size_t>(model_->sizeRoots()));
          checkOutput(IDAGetRootInfo(solver_, found.data()), "IDAGetRootInfo");
          updateModelState(time_);
          model_->applyRoots({found.begin(), found.end()});
          copyVec(model_->y(), yy_);
          copyVec(model_->yp(), yp_);

          // Nothing jumps at a root, so the integration goes on from that state with its last step.
          // The step IDA would choose is small enough to turn the error of the interpolated state
          // into voltages that stop the Newton iteration.
          RealT step;
          checkOutput(IDAGetLastStep(solver_, &step), "IDAGetLastStep");
          retval = restart(time_, false, step);
          if (time_ >= getMonitorTime(tf, dt_monitor, i, nsteps))
          {
            break;
          }
          retval = runSimulationStep(tf, dt_monitor, i, nsteps, step_callback);
        }
      }

      updateModelState(tf);

      return retval;
    }

    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::runSimulationStep(
        RealT tf, RealT dt_monitor, int step, int nsteps, const std::optional<StepCallback> callback)
    {
      const RealT tout = getMonitorTime(tf, dt_monitor, step, nsteps);
      if (has_history_)
      {
        return runWithHistory(tout, 0, 1, callback);
      }
      RealT tret;
      auto  retval = IDASolve(solver_, tout, &tret, yy_, yp_, IDA_NORMAL);
      checkOutput(retval, "IDASolve");
      time_ = tret;

      if (callback.has_value() || model_->monitoring())
      {
        // The callback may try to observe updated values in the model, so we
        // should update them here (At this point, the model's values are one
        // internal integrator step out of date)
        updateModelState(tret);

        if (model_->monitoring())
        {
          model_->printMonitoredVariables();
        }
        if (callback.has_value())
        {
          (*callback)(tret);
        }
      }

      return retval;
    }

    /**
     * @brief Integrate to `tf` one step at a time, for a model with delays.
     *
     * The model keeps the solution at every accepted step. A step ends where
     * a delayed value jumps, and the integration restarts there. A step also
     * ends where a delayed value turns, so that no step passes over a pulse.
     * The outputs are interpolated within each step, and are not kept.
     *
     * @param[in] tf Final time.
     * @param[in] dt Time between outputs, or zero.
     * @param[in] nsteps Number of outputs.
     * @param[in] callback Called at each output.
     * @return 0.
     *
     * @throws std::invalid_argument if `tf` is before the last accepted time.
     */
    template <class ScalarT, typename IdxT>
    int Ida<ScalarT, IdxT>::runWithHistory(RealT tf, RealT dt, int nsteps, const std::optional<StepCallback>& callback)
    {
      if (tf < time_)
      {
        throw std::invalid_argument("A model with delays requires increasing time");
      }

      const RealT caller_stop = newton_solver_.stop_time;
      const auto  nextStop    = [&]
      {
        const RealT arrival = model_->nextArrival();
        if (arrival < tf - arrivalTolerance(tf))
        {
          return arrival;
        }
        return tf;
      };

      constexpr long DEFAULT_MAX_STEPS = 500; // That of IDA

      long max_steps = static_cast<long>(max_steps_);
      if (max_steps == 0)
      {
        max_steps = DEFAULT_MAX_STEPS;
      }

      int output = 1;
      while (output < nsteps && getMonitorTime(tf, dt, output, nsteps) <= time_)
      {
        ++output;
      }

      long  steps = 0;
      RealT stop  = nextStop();
      if (time_ < tf)
      {
        setStopTime(stop);
      }
      while (time_ < tf)
      {
        if (max_steps > 0 && steps >= max_steps)
        {
          checkOutput(IDA_TOO_MUCH_WORK, "IDASolve");
        }
        RealT     t;
        const int status = IDASolve(solver_, stop, &t, yy_, yp_, IDA_ONE_STEP);
        checkOutput(status, "IDASolve");
        ++steps;

        // The outputs within the step, while IDA has its interpolant
        for (; output <= nsteps && getMonitorTime(tf, dt, output, nsteps) <= t; ++output)
        {
          steps = 0;
          if (callback || model_->monitoring())
          {
            const RealT tout = getMonitorTime(tf, dt, output, nsteps);
            interpolate(tout);
            updateModelState(tout);
            if (model_->monitoring())
            {
              model_->printMonitoredVariables();
            }
            if (callback)
            {
              (*callback)(tout);
            }
          }
        }

        interpolate(t);
        updateModelState(t);
        time_ = t;
        model_->acceptStep(t, false);

        const bool root = status == IDA_ROOT_RETURN;
        if (root)
        {
          std::vector<int> found(static_cast<size_t>(model_->sizeRoots()));
          checkOutput(IDAGetRootInfo(solver_, found.data()), "IDAGetRootInfo");
          model_->applyRoots({found.begin(), found.end()});
        }
        if (t == tf && caller_stop == tf)
        {
          // The caller restarts here, once for its events and the arrivals
          break;
        }

        // The solution continues through a zero crossing, but not through a jump
        const bool jump = model_->nextArrival() <= t + arrivalTolerance(t) && model_->applyArrival(t);
        if (root || jump)
        {
          RealT step = 0;
          if (!jump)
          {
            checkOutput(IDAGetLastStep(solver_, &step), "IDAGetLastStep");
          }
          copyVec(model_->y(), yy_);
          copyVec(model_->yp(), yp_);
          previous_stats_ = getStats();
          restart(t, jump, step);
        }

        // The accepted step can add an earlier arrival
        const RealT next = nextStop();
        if (t < tf && (root || jump || next != stop))
        {
          stop = next;
          setStopTime(stop);
        }
      }
      newton_solver_.stop_time = caller_stop;
      return 0;
    }

    /// Set the solution vectors to those at `t`, within the last step
    template <class ScalarT, typename IdxT>
    void Ida<ScalarT, IdxT>::interpolate(RealT t)
    {
      checkOutput(IDAGetDky(solver_, t, 0, yy_), "IDAGetDky");
      checkOutput(IDAGetDky(solver_, t, 1, yp_), "IDAGetDky");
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
        throw std::logic_error("A model with delays supports forward simulation only");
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
        throw std::logic_error("A model with delays supports forward simulation only");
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

      copyVec(yy, model->y());
      copyVec(yp, model->yp());
      model->updateTime(tres, 0.0);

      model->evaluateResidual();
      copyVec(model->getResidual(), rr);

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

      copyVec(yy, model->y());
      copyVec(yp, model->yp());
      model->updateTime(t, cj);

      model->evaluateJacobian();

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
      const auto xsize = static_cast<size_t>(N_VGetLength(x));
      const auto ysize = static_cast<size_t>(y.getSize());
      if (xsize != ysize)
      {
        GridKit::Utilities::Logger::error() << "N_Vector size (" << xsize << ") does not match vector size ("
                                            << y.getSize() << ").\n";
        throw SundialsException();
      }

      const ScalarT* xdata = N_VGetArrayPointer(x);
      std::copy_n(xdata, ysize, y.getData());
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
      const auto ysize = static_cast<size_t>(N_VGetLength(y));
      const auto xsize = static_cast<size_t>(x.getSize());
      if (xsize != ysize)
      {
        GridKit::Utilities::Logger::error() << "vector size (" << x.getSize() << ") does not match N_Vector size ("
                                            << ysize << ").\n";
        throw SundialsException();
      }

      const auto* xdata = x.getData();
      auto*       ydata = N_VGetArrayPointer(y);
      std::copy_n(xdata, xsize, ydata);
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
      const auto ysize = static_cast<size_t>(N_VGetLength(y));
      if (x.size() != ysize)
      {
        GridKit::Utilities::Logger::error() << "std::vector size (" << x.size() << ") does not match N_Vector size ("
                                            << ysize << ").\n";
        throw SundialsException();
      }

      ScalarT* ydata = N_VGetArrayPointer(y);
      std::copy(x.cbegin(), x.cend(), ydata);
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
      for (IdxT i = 0; i < model_->size(); ++i)
      {
        std::cout << yval[i] << " ";
      }
      for (IdxT i = 0; i < model_->size(); ++i)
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
      IdxT   N    = static_cast<IdxT>(N_VGetLength(y));
      std::cout << "{";
      std::cout << std::setprecision(5) << std::setw(7) << t;
      for (IdxT i = 0; i < N; ++i)
      {
        std::cout << ", " << yval[i];
      }
      std::cout << "},\n";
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
        static constexpr RealT FIXED_STEP_TOL_FAC = 1e100;
        setTolerance(mem, rel_tol, abs_tol_override, FIXED_STEP_TOL_FAC);

        /* We want the nonlinear solver tolerance to be ~rel_tol, but the with
         * the large tolerances set above, we need to choose this tolerance to
         * "undo" the fac scaling. */
        retval = IDASetNonlinConvCoef(mem, 1 / FIXED_STEP_TOL_FAC);
        checkOutput(retval, "IDASetNonlinConvCoef");

        static constexpr RealT DEFAULT_NONLIN_CONV_COEF_IC = 0.0033;

        retval = IDASetNonlinConvCoefIC(mem, DEFAULT_NONLIN_CONV_COEF_IC / FIXED_STEP_TOL_FAC);
        checkOutput(retval, "IDASetNonlinConvCoefIC");

        // Scale the IC line-search threshold with the same error weights.
        const RealT step_tol_ic = std::pow(std::numeric_limits<RealT>::epsilon(), 2.0 / 3.0);
        retval                  = IDASetStepToleranceIC(mem, step_tol_ic / FIXED_STEP_TOL_FAC);
        checkOutput(retval, "IDASetStepToleranceIC");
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
