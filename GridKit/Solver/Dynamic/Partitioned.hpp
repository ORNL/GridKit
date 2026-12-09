#pragma once

#include <functional>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <nvector/nvector_serial.h>
#include <sundials/sundials_context.h>
#include <sundials/sundials_linearsolver.h>
#include <sundials/sundials_matrix.h>

#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Solver/Dynamic/DynamicSolver.hpp>

#include <arkode/arkode_pdaestep.h>

namespace AnalysisManager
{
  namespace Sundials
  {
    // TODO: remove once model supports partitioning
    using Mask = std::vector<bool>;

    struct PartitionedStats
    {
      long int num_steps_                        = 0;
      long int num_component_residual_evals_     = 0;
      long int num_component_linear_setups_      = 0;
      long int num_component_error_test_fails_   = 0;
      long int num_component_nonlinear_iters_    = 0;
      long int num_component_nonlinear_failures_ = 0;
      long int num_coupling_linear_setups_       = 0;
      long int num_coupling_nonlinear_iters_     = 0;
      long int num_coupling_nonlinear_failures_  = 0;

      std::string report() const;
    };

    // TODO: unify with SundialsException
    class PartitionedException : public std::runtime_error
    {
    public:
      explicit PartitionedException(const std::string& message)
        : std::runtime_error(message)
      {
      }
    };

    /**
     * @brief Partitioned DAE integrator on the SUNDIALS partitioned stepper
     *
     * With GRIDKIT_ENABLE_SUNDIALS_SPARSE and a model Jacobian, partitions are
     * solved with KLU and restarts recompute consistent algebraic variables.
     * Otherwise partitions use GMRES and restarts keep the algebraic variables.
     */
    template <class ScalarT, typename IdxT>
    class Partitioned : public DynamicSolver<ScalarT, IdxT>
    {
      using DynamicSolver<ScalarT, IdxT>::model_;

      using EvaluatorT = GridKit::Model::Evaluator<ScalarT, IdxT>;
      using RealT      = typename GridKit::ScalarTraits<ScalarT>::RealT;
      using VectorT    = typename EvaluatorT::VectorT;

    public:
      Partitioned(EvaluatorT*              model,
                  std::vector<Mask>        component_masks,
                  Mask                     coupling_mask,
                  std::vector<EvaluatorT*> partition_models = {});
      ~Partitioned() override;

      int configureSimulation();
      int initializeSimulation(RealT t0);
      int runSimulation(
          RealT                                     tf,
          RealT                                     dt_monitor    = 0,
          std::optional<std::function<void(RealT)>> step_callback = {});
      int deleteSimulation();

      void setFixedStep(ScalarT time_step);
      void setInitialStep(ScalarT time_step);
      using DynamicSolver<ScalarT, IdxT>::setTolerance;
      void setTolerance(ScalarT rel_tol, ScalarT abs_tol_override) override;
      void setMaxSteps(IdxT max_steps) override;
      void setMaxCouplingIterations(int max_iterations);
      void setConsistentTolerance(ScalarT tolerance);
      void setConsistentLineSearch(bool line_search);
      void setConsistentMaxSetupCalls(long int max_setup_calls);

      PartitionedStats getStats() const;

    private:
      static int ComponentResidual(int      partition,
                                   RealT    t,
                                   N_Vector y,
                                   N_Vector w,
                                   N_Vector yp,
                                   N_Vector residual,
                                   void*    user_data);
      static int ComponentJacTimes(int      partition,
                                   RealT    t,
                                   N_Vector y,
                                   N_Vector w,
                                   N_Vector yp,
                                   N_Vector residual,
                                   N_Vector v,
                                   N_Vector Jv,
                                   RealT    cj,
                                   void*    user_data,
                                   N_Vector tmp1,
                                   N_Vector tmp2);
      static int AlgebraicResidual(RealT    t,
                                   N_Vector y,
                                   N_Vector w,
                                   N_Vector residual,
                                   void*    user_data);
      static int AlgebraicJacTimes(RealT    t,
                                   N_Vector y,
                                   N_Vector w,
                                   N_Vector v,
                                   N_Vector Jv,
                                   void*    user_data,
                                   N_Vector tmp);
      static int AdvancePartitions(void* arkode_mem,
                                   int   partitions,
                                   void* user_data);

      int componentResidual(int      partition,
                            RealT    t,
                            N_Vector y,
                            N_Vector w,
                            N_Vector yp,
                            N_Vector residual);
      int componentJacTimes(int      partition,
                            RealT    t,
                            RealT    cj,
                            N_Vector y,
                            N_Vector w,
                            N_Vector yp,
                            N_Vector v,
                            N_Vector Jv);
      int algebraicResidual(RealT    t,
                            N_Vector y,
                            N_Vector w,
                            N_Vector residual);
      int algebraicJacTimes(RealT    t,
                            N_Vector y,
                            N_Vector w,
                            N_Vector v,
                            N_Vector Jv);
      int componentJacobian(int       partition,
                            RealT     t,
                            RealT     cj,
                            N_Vector  y,
                            N_Vector  w,
                            N_Vector  yp,
                            SUNMatrix jacobian);
      int algebraicJacobian(RealT     t,
                            N_Vector  y,
                            N_Vector  w,
                            SUNMatrix jacobian);
      int consistentResidual(N_Vector u, N_Vector residual);
      int consistentJacobian(N_Vector u, SUNMatrix jacobian);

      void      validateAndBuildIndices();
      void      allocateStateVectors();
      void      createSolver(RealT t0);
      void      freeSolver();
      void      configurePartitionSolvers(RealT t0);
      void      configureTolerances();
      void      solveConsistentAlgebraic(RealT t0);
      void      computeConsistentDerivatives(RealT t0);
      int       evaluateJacobianIfChanged(RealT t, RealT cj);
      SUNMatrix createBlockMatrix(const std::vector<IdxT>& block_indices, size_t block, RealT t0);
      void      fillBlockJacobian(size_t block, SUNMatrix jacobian);

      static int ComponentJacobian(int       partition,
                                   RealT     t,
                                   RealT     cj,
                                   N_Vector  y,
                                   N_Vector  w,
                                   N_Vector  yp,
                                   N_Vector  residual,
                                   SUNMatrix jacobian,
                                   void*     user_data);
      static int AlgebraicJacobian(RealT     t,
                                   N_Vector  y,
                                   N_Vector  w,
                                   SUNMatrix jacobian,
                                   void*     user_data);

      static int ConsistentResidual(N_Vector u, N_Vector residual, void* user_data);
      static int ConsistentJacobian(N_Vector  u,
                                    N_Vector  residual,
                                    SUNMatrix jacobian,
                                    void*     user_data,
                                    N_Vector  tmp1,
                                    N_Vector  tmp2);

      void updateModelState(RealT t);
      void scatterFullState(N_Vector y);
      void scatterAlgebraicState(N_Vector y, N_Vector w);
      void scatterComponentState(int partition, N_Vector y, N_Vector yp);
      void scatterCoupling(int partition, N_Vector w);
      void multiplyMaskedJacobian(const std::vector<IdxT>& indices,
                                  N_Vector                 v,
                                  N_Vector                 Jv);

      void        gather(const VectorT&           source,
                         const std::vector<IdxT>& indices,
                         N_Vector                 destination) const;
      void        scatter(N_Vector                 source,
                          const std::vector<IdxT>& indices,
                          VectorT&                 destination) const;
      void        scatterValues(N_Vector                 source,
                                const std::vector<IdxT>& indices,
                                ScalarT*                 destination) const;
      static void checkOutput(int retval, const char* function_name);
      static void checkAllocation(const void* pointer, const char* function_name);
      int         getMonitorStepCount(RealT tf, RealT dt_monitor) const;
      RealT       getMonitorTime(RealT tf,
                                 RealT dt_monitor,
                                 int   step,
                                 int   steps) const;

      std::vector<Mask>                      component_masks_;
      // Evaluators of each partition's equations (the full model when none are given)
      std::vector<EvaluatorT*>               partition_models_;
      Mask                                   coupling_mask_;
      std::vector<std::vector<IdxT>>         differential_indices_;
      std::vector<std::vector<IdxT>>         algebraic_indices_;
      std::vector<std::vector<IdxT>>         component_indices_;
      std::vector<IdxT>                      coupling_indices_;
      std::vector<IdxT>                      all_algebraic_indices_;
      // Positions in w of each partition model's external variables
      std::vector<std::vector<size_t>>       external_positions_;
      bool                                   partition_externals_{false}; ///< Each partition model reads w from its own storage
      size_t                                 algebraic_block_{};          ///< Jacobian block of all algebraic variables
      bool                                   use_direct_{false};          ///< KLU solvers and consistent restarts
      RealT                                  consistent_time_{};
      // Point of the cached Jacobian for Jacobian-vector products. The direct
      // solvers bypass the cache, which is safe because a run never mixes the two.
      bool                                   jacobian_is_current_{false};
      RealT                                  jacobian_time_{};
      RealT                                  jacobian_cj_{};
      std::vector<RealT>                     jacobian_y_;
      std::vector<RealT>                     jacobian_yp_;
      std::vector<std::vector<sunindextype>> block_pointers_;
      std::vector<std::vector<sunindextype>> block_columns_;
      std::vector<std::vector<IdxT>>         block_entries_;

      SUNContext                   context_{};
      void*                        solver_{};
      std::vector<N_Vector>        x_;
      std::vector<N_Vector>        z_;
      std::vector<N_Vector>        xp_;
      std::vector<N_Vector>        zp_;
      N_Vector                     w_{};
      N_Vector                     wp_{};
      N_Vector                     y_{};
      N_Vector                     yp_{};
      SUNLinearSolver              algebraic_linear_solver_{};
      std::vector<SUNLinearSolver> component_linear_solvers_;
      SUNMatrix                    algebraic_matrix_{};
      std::vector<SUNMatrix>       component_matrices_;

      RealT t_init_{};
      RealT time_step_{};    ///< Fixed outer step, or 0 for adaptive outer steps
      RealT initial_step_{}; ///< First adaptive outer step after each restart
      RealT rel_tol_{1.0e-5};
      RealT abs_tol_override_{};
      IdxT  max_steps_{};
      int   max_coupling_iterations_{16};

      // Settings of the KINSOL solve for consistent algebraic variables at restarts
      RealT    consistent_tolerance_{1.0e-10};
      bool     consistent_line_search_{true};
      long int consistent_max_setup_calls_{1};
    };
  } // namespace Sundials
} // namespace AnalysisManager
