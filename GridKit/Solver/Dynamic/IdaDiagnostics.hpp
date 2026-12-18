#pragma once

#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <memory>
#include <stdexcept>
#include <type_traits>

#include <idas/idas.h>
#include <idas/idas_ls.h>

namespace AnalysisManager::Sundials
{
  /// Local version of the ida-stats-helper recorder for the EMT history loop.
  /// Keep the raw IDA counters at both sides of ReInit so IC work is separable.
  class IdaStepHistoryRecorder
  {
    using Clock  = std::chrono::steady_clock;
    using Vector = std::unique_ptr<std::remove_pointer_t<N_Vector>, decltype(&N_VDestroy)>;

  public:
    IdaStepHistoryRecorder(void* solver, N_Vector y, double t)
      : solver_(solver)
    {
      const char* path = std::getenv("GRIDKIT_IDA_STEPS");
      if (!path || !*path)
      {
        return;
      }
      out_.exceptions(std::ios::badbit | std::ios::failbit);
      out_.open(path, t == 0 ? std::ios::trunc : std::ios::app);
      out_ << std::setprecision(17);
      if (t == 0)
      {
        out_ << "kind,t,ida_t,h,h_next,order,next_order,h_initial,cj,jacobian_step,jacobian_time,jacobian_cj,"
                "steps,residual_evals,linear_solver_setups,error_test_failures,backtrack_operations,"
                "iterations,convergence_failures,step_solve_failures,jacobian_evals,linear_iterations,"
                "linear_convergence_failures,linear_residual_evals,preconditioner_evals,preconditioner_solves,"
                "jtimes_setup_evals,jtimes_evals,last_linear_flag,root_evals,wrms_error,solve_us,arrival\n";
      }
      errors_.reset(N_VClone(y));
      weights_.reset(N_VClone(y));
      if (!errors_ || !weights_)
      {
        throw std::bad_alloc();
      }
      record(t == 0 ? "initial" : "event", t);
    }

    bool enabled() const
    {
      return out_.is_open();
    }

    void beginStep()
    {
      if (out_.is_open())
      {
        start_ = Clock::now();
      }
    }

    void endStep()
    {
      if (out_.is_open())
      {
        elapsed_ = std::chrono::duration<double, std::micro>(Clock::now() - start_).count();
      }
    }

    void record(const char* kind, double t, bool step = false, bool arrival = false)
    {
      if (!out_.is_open())
      {
        return;
      }
      long        steps, residuals, setups, fails, iterations, convergence, jac_step;
      int         order, next_order;
      sunrealtype h_initial, h, next_h, time, cj, jac_time, jac_cj;
      check(IDAGetIntegratorStats(solver_, &steps, &residuals, &setups, &fails, &order, &next_order, &h_initial, &h, &next_h, &time));
      check(IDAGetNonlinSolvStats(solver_, &iterations, &convergence));
      check(IDAGetCurrentCj(solver_, &cj));
      check(IDAGetJacNumSteps(solver_, &jac_step));
      check(IDAGetJacTime(solver_, &jac_time));
      check(IDAGetJacCj(solver_, &jac_cj));

      const auto count = [&](auto getter)
      {
        long value;
        check(getter(solver_, &value));
        return value;
      };
      double error = 0;
      if (step)
      {
        check(IDAGetEstLocalErrors(solver_, errors_.get()));
        check(IDAGetErrWeights(solver_, weights_.get()));
        error = N_VWrmsNorm(errors_.get(), weights_.get());
      }
      out_ << kind << ',' << t << ',' << time << ',' << h << ',' << next_h << ',' << order << ',' << next_order
           << ',' << h_initial << ',' << cj << ',' << jac_step << ',' << jac_time << ',' << jac_cj << ','
           << steps << ',' << residuals << ',' << setups << ',' << fails << ',' << count(IDAGetNumBacktrackOps)
           << ',' << iterations << ',' << convergence << ',' << count(IDAGetNumStepSolveFails)
           << ',' << count(IDAGetNumJacEvals) << ',' << count(IDAGetNumLinIters) << ',' << count(IDAGetNumLinConvFails)
           << ',' << count(IDAGetNumLinResEvals) << ',' << count(IDAGetNumPrecEvals) << ',' << count(IDAGetNumPrecSolves)
           << ',' << count(IDAGetNumJTSetupEvals) << ',' << count(IDAGetNumJtimesEvals) << ',' << count(IDAGetLastLinFlag)
           << ',' << count(IDAGetNumGEvals) << ',' << error << ',' << (step ? elapsed_ : 0) << ',' << arrival << '\n';
    }

  private:
    static void check(int status)
    {
      if (status != IDA_SUCCESS)
      {
        throw std::runtime_error("Could not read IDA diagnostics");
      }
    }

    void*             solver_;
    std::ofstream     out_;
    Vector            errors_{nullptr, N_VDestroy};
    Vector            weights_{nullptr, N_VDestroy};
    Clock::time_point start_;
    double            elapsed_{};
  };
} // namespace AnalysisManager::Sundials
