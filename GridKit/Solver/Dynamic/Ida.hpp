
#pragma once

#include <exception>
#include <functional>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

#include <nvector/nvector_serial.h>
#include <sundials/sundials_context.h>
#include <sundials/sundials_nonlinearsolver.h>
#include <sunlinsol/sunlinsol_dense.h>  /* access to dense linear solver        */
#include <sunmatrix/sunmatrix_sparse.h> /* access to sparse SUNMatrix           */

#include <GridKit/Definitions.hpp>

#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
#include <sunlinsol/sunlinsol_klu.h> /* access to KLU linear solver          */

#include <GridKit/Solver/Dynamic/BlockKlu.hpp>
#endif

#include <GridKit/Model/EvaluationView.hpp>
#include <GridKit/Model/Evaluator.hpp>

namespace GridKit::Parallel
{
  class Exchange;
}

#include <GridKit/Solver/Dynamic/DynamicSolver.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace AnalysisManager
{
  namespace Sundials
  {
    using Log = ::GridKit::Utilities::Logger;

    struct IdaStats
    {
      long int num_steps_                       = 0;
      long int num_residual_evals_              = 0;
      long int num_linear_decompositions_       = 0;
      long int num_error_test_fails_            = 0;
      long int num_nonlinear_iters_             = 0;
      long int num_nonlinear_convergence_fails_ = 0;

      IdaStats&   operator+=(const IdaStats& other);
      std::string report() const;
    };

    enum class IdaConsistentICType
    {
      Y,
      YA_YDP
    };

    template <class ScalarT, typename IdxT>
    class Ida : public DynamicSolver<ScalarT, IdxT>
    {
      using DynamicSolver<ScalarT, IdxT>::model_;

      using EvaluatorT   = GridKit::Model::Evaluator<ScalarT, IdxT>;
      using RealT        = typename GridKit::ScalarTraits<ScalarT>::RealT;
      using VectorT      = typename EvaluatorT::VectorT;
      using StepCallback = std::function<void(RealT)>;

    public:
      Ida(GridKit::Model::Evaluator<ScalarT, IdxT>* model, GridKit::Parallel::Exchange* exchange = nullptr);
      ~Ida();

      int configureSimulation();
      int configureLinearSolver();
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
      int configureLinearSolverSparse();

      BlockKlu::Stats blockStats() const
      {
        return block_klu_ && linearSolver_ ? BlockKlu::stats(linearSolver_) : BlockKlu::Stats{};
      }

      /// Measured factor storage and solve time per independent part.
      std::vector<BlockKlu::Cost> blockCosts() const
      {
        if (!block_klu_ || !linearSolver_)
        {
          throw std::logic_error("Block KLU is not configured");
        }
        return BlockKlu::costs(linearSolver_);
      }

      /// Select block KLU. Without a physical interface the elimination tree determines the parts.
      void setBlockKlu(std::vector<sunindextype> interface = {}, bool measure = false)
      {
        block_klu_     = true;
        measure_parts_ = measure;
        interface_     = std::move(interface);
      }
#endif
      int  configureLinearSolverDense();
      int  getDefaultInitialCondition();
      int  initializeSimulation(RealT t0, bool findConsistent = true);
      int  restartSimulation(bool findConsistent, std::optional<RealT> correction_tol = {});
      void setStopTime(RealT time);

      int getStepCount(RealT tf, RealT dt) const;

      int runSimulation(RealT tf, RealT dt_monitor = 0, std::optional<StepCallback> step_callback = {});
      int runSimulationStep(RealT                       tf,
                            RealT                       dt_monitor,
                            int                         step,
                            int                         nsteps,
                            std::optional<StepCallback> callback = {});
      int deleteSimulation();

      int configureQuadrature();
      int initializeQuadrature();
      int runSimulationQuadrature(RealT tf, RealT dt_monitor = 0);
      int deleteQuadrature();

      int configureAdjoint();
      int configureLinearSolverBackward();
      int initializeAdjoint(IdxT steps = 100);
      int initializeBackwardSimulation(RealT tf);
      int runForwardSimulation(RealT tf, RealT dt_monitor = 0);
      int runBackwardSimulation(RealT t0);
      int deleteAdjoint();
      int deleteBackwardSimulation();

      int saveInitialCondition()
      {
        N_VScale(1.0, yy_, yy0_);
        N_VScale(1.0, yp_, yp0_);
        return 0;
      }

      int getSavedInitialCondition()
      {
        N_VScale(1.0, yy0_, yy_);
        N_VScale(1.0, yp0_, yp_);
        return 0;
      }

      /// Whether IDA reached the requested endpoint within its time tolerance.
      bool reached(RealT target) const;

      RealT getInitialTime()
      {
        return t_init_;
      }

      const RealT* getIntegral() const
      {
        return N_VGetArrayPointer(q_);
      }

      RealT* getIntegral()
      {
        return N_VGetArrayPointer(q_);
      }

      const RealT* getAdjointIntegral() const
      {
        return N_VGetArrayPointer(qB_);
      }

      RealT* getAdjointIntegral()
      {
        return N_VGetArrayPointer(qB_);
      }

      void printOutput(RealT t) const;
      void printSpecial(RealT t, N_Vector x) const;
      void printFinalStats() const;

      /// Report IDA returns without changing the integration or monitor cadence.
      void setStepTrace(bool enabled)
      {
        trace_steps_ = enabled;
      }

      void setFixedStep(ScalarT time_step);
      void setBackwardFixedStep(ScalarT time_step);
      using DynamicSolver<ScalarT, IdxT>::setTolerance;
      void setTolerance(ScalarT rel_tol, ScalarT abs_tol_override) override;
      void setBackwardTolerance(ScalarT rel_tol, ScalarT abs_tol_override = 0);
      void setQuadratureTolerance(ScalarT rel_tol,
                                  ScalarT abs_tol_override = 0);
      void setBackwardQuadratureTolerance(ScalarT rel_tol,
                                          ScalarT abs_tol_override = 0);
      void setSuppressAlgebraicErrors(bool suppress);
      void setJacobianUpdateThreshold(RealT threshold);
      void setBackwardSuppressAlgebraicErrors(bool suppress);
      void setConsistentICType(IdaConsistentICType consistent_ic_type);
      void setMaxSteps(IdxT maxSteps) override;
      void setBackwardMaxSteps(IdxT maxSteps);
      void setMaxOrder(int max_order);
      void setBackwardMaxOrder(int max_order);

      IdaStats getStats() const;

      /// Cumulative time in IDACalcIC since initializeSimulation.
      double icSeconds() const
      {
        return ic_seconds_;
      }

#if defined(GRIDKIT_ENABLE_MPI) && defined(GRIDKIT_ENABLE_SUNDIALS_SPARSE)
      /// Local distributed Jacobian assembly, excluding halo exchange and status reduction.
      double jacobianSeconds() const
      {
        return jacobian_seconds_;
      }
#endif

    private:
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
      bool                      block_klu_{false};
      bool                      measure_parts_{false};
      std::vector<sunindextype> interface_;
#endif
#ifdef GRIDKIT_ENABLE_MPI
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
      double jacobian_seconds_{};
#endif
      GridKit::Parallel::Exchange*             exchange_{};
      GridKit::Model::EvaluationView<ScalarT>* view_{};
      N_Vector                                 local_y_{}, local_yp_{};
      static int                               distributedResidual(RealT, N_Vector, N_Vector, N_Vector, void*);
      static int                               distributedJacobian(RealT, N_Vector, N_Vector, N_Vector, RealT, void*);
      static int                               distributedProduct(RealT, N_Vector, N_Vector, N_Vector, N_Vector, N_Vector, RealT, void*, N_Vector, N_Vector);
      static int                               distributedRoots(RealT, N_Vector, N_Vector, RealT*, void*);
#endif

      static int Roots(RealT t, N_Vector yy, N_Vector yp, RealT* roots, void* user_data);

      static int Residual(RealT    t,
                          N_Vector yy,
                          N_Vector yp,
                          N_Vector rr,
                          void*    user_data);

      static int fixedStepJacobian(RealT t, RealT cj, N_Vector y, N_Vector yp, N_Vector residual, SUNMatrix J, void* data, N_Vector trial, N_Vector rate, N_Vector result);

      static int Jac(RealT     t,
                     RealT     cj,
                     N_Vector  yy,
                     N_Vector  yp,
                     N_Vector  resvec,
                     SUNMatrix J,
                     void*     user_data,
                     N_Vector  tmp1,
                     N_Vector  tmp2,
                     N_Vector  tmp3);

      static int Integrand(RealT    t,
                           N_Vector yy,
                           N_Vector yp,
                           N_Vector rhsQ,
                           void*    user_data);

      static int adjointResidual(RealT    t,
                                 N_Vector yy,
                                 N_Vector yp,
                                 N_Vector yyB,
                                 N_Vector ypB,
                                 N_Vector rrB,
                                 void*    user_data);

      static int adjointIntegrand(RealT    t,
                                  N_Vector yy,
                                  N_Vector yp,
                                  N_Vector yyB,
                                  N_Vector ypB,
                                  N_Vector rhsQB,
                                  void*    user_data);

      RealT getMonitorTime(RealT tf, RealT dt_monitor, int step, int nsteps) const;
      RealT historyStop(RealT arrival, RealT tf) const;
      int   getIDAConsistentICType() const;
      void  updateModelState(RealT t);
      void  interpolate(RealT t);
      bool  applyArrivals();
      int   resume(bool jump, std::optional<RealT> correction_tol = {});
      int   restart(bool findConsistent, std::optional<RealT> correction_tol = {});

      static RealT timeTolerance(RealT t);

    private:
      static constexpr ScalarT DEFAULT_REL_TOL    = 1e-5;
      static constexpr RealT   FIXED_STEP_TOL_FAC = 1e100;
      void                     setICTolerances(void* mem, RealT scale, std::optional<RealT> correction_tol = {});

      void*           solver_{};
      SUNContext      context_{};
      SUNMatrix       JacobianMat_{};
      SUNMatrix       JacobianMatB_{};
      SUNLinearSolver linearSolver_{};

      /// Newton iteration for adaptive steps with suppressed algebraic errors.
      struct NewtonSolver
      {
        SUNNonlinearSolver solver{};
        sunrealtype        first_norm{};
        sunrealtype        norm{};
        sunrealtype        stop_time{std::numeric_limits<sunrealtype>::infinity()}; ///< Time the integration stops at

        static int solve(SUNNonlinearSolver solver, N_Vector y0, N_Vector y, N_Vector weights, sunrealtype tol, sunbooleantype setup, void* mem);

        static int convergenceTest(SUNNonlinearSolver solver, N_Vector y, N_Vector delta, sunrealtype tol, N_Vector weights, void* data);

        static SUNErrCode getUpdateNorm(sunrealtype* norm, void* data)
        {
          *norm = static_cast<NewtonSolver*>(data)->norm;
          return SUN_SUCCESS;
        }
      };

      NewtonSolver    newton_solver_;
      SUNLinearSolver linearSolverB_{};

      RealT t_init_{};
      RealT time_{};      ///< Time that the integration reached
      bool  root_{false}; ///< Whether the integration restarts there after a root

      N_Vector yy_{};  ///< Solution vector
      N_Vector yp_{};  ///< Solution derivatives vector
      N_Vector tag_{}; ///< Tags differential variables
      N_Vector q_{};   ///< Integrand vector

      N_Vector yy0_{}; ///< Storage for initial values
      N_Vector yp0_{}; ///< Storage for initial derivatives

      N_Vector yyB_{}; ///< Adjoint solution vector
      N_Vector ypB_{}; ///< Adjoint solution derivatives vector
      N_Vector qB_{};  ///< Backward integrand vector

      double   ic_seconds_{};
      IdaStats previous_stats_; ///< Statistics before the last restart
      bool     trace_steps_{false};
      void     traceStep(int status, RealT arrival) const;

      int backwardID_{};

      RealT               time_step_{};
      RealT               rel_tol_{DEFAULT_REL_TOL};
      RealT               abs_tol_override_{};
      IdxT                max_steps_{};
      int                 max_order_{5};
      bool                suppress_alg_{false};
      IdaConsistentICType consistent_ic_type_{IdaConsistentICType::YA_YDP};

      RealT backward_time_step_{};
      RealT backward_rel_tol_{DEFAULT_REL_TOL};
      RealT backward_abs_tol_override_{};
      IdxT  backward_max_steps_{};
      int   backward_max_order_{5};
      bool  backward_suppress_alg_{false};

      RealT quadrature_rel_tol_{0.1 * DEFAULT_REL_TOL};
      RealT quadrature_abs_tol_override_{};

      RealT backward_quadrature_rel_tol_{0.1 * DEFAULT_REL_TOL};
      RealT backward_quadrature_abs_tol_override_{};

    private:
      // static void copyMat(Model::Evaluator::Mat& J, SlsMat Jida);
      static void copyVec(const N_Vector x, VectorT& y);
      static void copyVec(const VectorT& x, N_Vector y);
      static void copyVec(const std::vector<bool>& x, N_Vector y);

      // int check_flag(void *flagvalue, const char *funcname, int opt);
      static void checkAllocation(void* v, const char* functionName);
      static void checkOutput(int retval, const char* functionName);

      void setIDAOptions(void*   mem,
                         ScalarT time_step,
                         ScalarT rel_tol,
                         ScalarT abs_tol_override,
                         IdxT    max_steps,
                         int     max_order,
                         bool    suppress_alg);
      void setTolerance(void*   mem,
                        ScalarT rel_tol,
                        ScalarT abs_tol_override,
                        ScalarT tol_fac = 1);
      void setQuadratureTolerance(void*   mem,
                                  ScalarT rel_tol,
                                  ScalarT abs_tol_override);
    };

    /// Simple exception to use within Ida class.
    class SundialsException : public std::exception
    {
      virtual const char* what() const throw()
      {
        return "Method in Ida class failed!\n";
      }
    };

  } // namespace Sundials

} // namespace AnalysisManager
