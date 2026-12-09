#include "Partitioned.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

#include <nvector/nvector_manyvector.h>
#include <sunlinsol/sunlinsol_spgmr.h>
#include <sunmatrix/sunmatrix_sparse.h>

#include <GridKit/Definitions.hpp>
#include <GridKit/Solver/Dynamic/Partitioned/ManyVectorKlu.hpp>
#include <GridKit/Solver/Dynamic/Partitioned/ManyVectorSchur.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

#include <arkode/arkode.h>
#include <ida/ida.h>
#include <ida/ida_ls.h>

#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
#include <kinsol/kinsol.h>
#include <sunlinsol/sunlinsol_klu.h>
#endif

namespace AnalysisManager
{
  namespace Sundials
  {
    std::string PartitionedStats::report() const
    {
      static constexpr int label_width = 39;
      static constexpr int
                        stat_width = 12;
      std::stringstream out;
      out << std::setw(label_width) << "Outer steps" << " : "
          << std::setw(stat_width) << num_steps_ << '\n'
          << std::setw(label_width) << "Component residual evaluations" << " : "
          << std::setw(stat_width) << num_component_residual_evals_ << '\n'
          << std::setw(label_width) << "Component linear setups" << " : "
          << std::setw(stat_width) << num_component_linear_setups_ << '\n'
          << std::setw(label_width) << "Component error test failures" << " : "
          << std::setw(stat_width) << num_component_error_test_fails_ << '\n'
          << std::setw(label_width) << "Component nonlinear iterations" << " : "
          << std::setw(stat_width) << num_component_nonlinear_iters_ << '\n'
          << std::setw(label_width) << "Component nonlinear failures" << " : "
          << std::setw(stat_width) << num_component_nonlinear_failures_ << '\n'
          << std::setw(label_width) << "Coupling linear setups" << " : "
          << std::setw(stat_width) << num_coupling_linear_setups_ << '\n'
          << std::setw(label_width) << "Coupling nonlinear iterations" << " : "
          << std::setw(stat_width) << num_coupling_nonlinear_iters_ << '\n'
          << std::setw(label_width) << "Coupling nonlinear failures" << " : "
          << std::setw(stat_width) << num_coupling_nonlinear_failures_;
      return out.str();
    }

    template <class ScalarT, typename IdxT>
    Partitioned<ScalarT, IdxT>::Partitioned(EvaluatorT*              model,
                                            std::vector<Mask>        component_masks,
                                            Mask                     coupling_mask,
                                            std::vector<EvaluatorT*> partition_models)
      : DynamicSolver<ScalarT, IdxT>(model),
        component_masks_(std::move(component_masks)),
        partition_models_(std::move(partition_models)),
        coupling_mask_(std::move(coupling_mask))
    {
      // TODO: require partition models once each partition has its own storage
      if (partition_models_.empty())
      {
        partition_models_.assign(component_masks_.size(), model_);
      }
      checkOutput(SUNContext_Create(SUN_COMM_NULL, &context_),
                  "SUNContext_Create");
    }

    template <class ScalarT, typename IdxT>
    Partitioned<ScalarT, IdxT>::~Partitioned()
    {
      deleteSimulation();
      SUNContext_Free(&context_);
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::configureSimulation()
    {
      checkOutput(model_->initialize(), "Evaluator::initialize");
      checkOutput(model_->tagDifferentiable(), "Evaluator::tagDifferentiable");
      validateAndBuildIndices();
      allocateStateVectors();
      use_direct_ = false;
      if (model_->hasJacobian())
      {
        use_direct_ = manyVectorKluAvailable();
      }
      return 0;
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::initializeSimulation(RealT t0)
    {
      if (use_direct_)
      {
        solveConsistentAlgebraic(t0);
        computeConsistentDerivatives(t0);
      }
      else
      {
        GridKit::Utilities::Logger::warning()
            << "Partitioned restarts at t = " << t0 << " without recomputing consistent algebraic variables\n";
      }

      // An event can change the model at the same state
      jacobian_is_current_ = false;

      // Honor state changes made between configureSimulation and initialization.
      for (size_t partition = 0; partition < component_masks_.size(); partition++)
      {
        gather(model_->y(), differential_indices_[partition], x_[partition]);
        gather(model_->y(), algebraic_indices_[partition], z_[partition]);
        gather(model_->yp(), differential_indices_[partition], xp_[partition]);
        gather(model_->yp(), algebraic_indices_[partition], zp_[partition]);
      }
      gather(model_->y(), coupling_indices_, w_);
      gather(model_->yp(), coupling_indices_, wp_);

      createSolver(t0);
      t_init_ = t0;

      if (model_->monitoring())
      {
        updateModelState(t0);
        model_->printMonitoredVariables();
      }
      return 0;
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::consistentResidual(N_Vector u, N_Vector residual)
    {
      // TODO: remove scattering
      scatter(u, all_algebraic_indices_, model_->y());
      model_->updateTime(consistent_time_, 0.0);
      const int retval = model_->evaluateResidual();
      if (retval == 0)
      {
        gather(model_->getResidual(), all_algebraic_indices_, residual);
      }
      return retval;
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::consistentJacobian(N_Vector u, SUNMatrix jacobian)
    {
      // TODO: remove scattering
      scatter(u, all_algebraic_indices_, model_->y());
      model_->updateTime(consistent_time_, 0.0);
      const int retval = model_->evaluateJacobian();
      if (retval == 0)
      {
        fillBlockJacobian(algebraic_block_, jacobian);
      }
      return retval;
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::componentJacobian(
        int partition, RealT t, RealT cj, N_Vector y, N_Vector w, N_Vector yp, SUNMatrix jacobian)
    {
      const auto  part      = static_cast<size_t>(partition);
      EvaluatorT* evaluator = partition_models_[part];
      scatterComponentState(partition, y, yp);
      scatterCoupling(partition, w);
      evaluator->updateTime(t, cj);
      const int retval = evaluator->evaluateJacobian();
      if (retval == 0)
      {
        fillBlockJacobian(part, jacobian);
      }
      return retval;
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::algebraicJacobian(
        RealT t, N_Vector y, N_Vector w, SUNMatrix jacobian)
    {
      scatterAlgebraicState(y, w);
      model_->updateTime(t, 0.0);
      const int retval = model_->evaluateJacobian();
      if (retval == 0)
      {
        fillBlockJacobian(algebraic_block_, jacobian);
      }
      return retval;
    }

    /**
     * @brief Copies one block of the model Jacobian into a sparse matrix.
     *
     * Blocks 0 to P - 1 are the partitions and block P holds all algebraic variables.
     * A partition block comes from the partition model's Jacobian when one is given.
     */
    // TODO: replace with block accessors once the model supports partitioning
    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::fillBlockJacobian(size_t block, SUNMatrix jacobian)
    {
      EvaluatorT* evaluator = model_;
      if (block != algebraic_block_)
      {
        evaluator = partition_models_[block];
      }
      const std::vector<sunindextype>& block_pointers = block_pointers_[block];
      const std::vector<sunindextype>& block_columns  = block_columns_[block];
      const std::vector<IdxT>&         block_entries  = block_entries_[block];
      const RealT*                     values         = evaluator->getCsrJacobian()->getValues();
      sunindextype*                    pointers       = SUNSparseMatrix_IndexPointers(jacobian);
      sunindextype*                    indices        = SUNSparseMatrix_IndexValues(jacobian);
      sunrealtype*                     data           = SUNSparseMatrix_Data(jacobian);

      for (size_t row = 0; row < block_pointers.size(); row++)
      {
        pointers[row] = block_pointers[row];
      }
      for (size_t stored = 0; stored < block_entries.size(); stored++)
      {
        const IdxT entry = block_entries[stored];
        indices[stored]  = block_columns[stored];
        data[stored]     = values[entry];
      }
    }

    /**
     * @brief Allocates a sparse matrix for one block of the model Jacobian.
     *
     * Also records where each block entry sits in the model Jacobian. A
     * partition model's Jacobian uses global indices, so the same maps apply.
     */
    template <class ScalarT, typename IdxT>
    SUNMatrix Partitioned<ScalarT, IdxT>::createBlockMatrix(
        const std::vector<IdxT>& block_indices, size_t block, RealT t0)
    {
      EvaluatorT* evaluator = model_;
      if (block != algebraic_block_)
      {
        evaluator = partition_models_[block];
      }
      evaluator->updateTime(t0, 1.0);
      checkOutput(evaluator->evaluateJacobian(), "Evaluator::evaluateJacobian");
      jacobian_is_current_ = false;

      std::vector<sunindextype> local_column(static_cast<size_t>(model_->size()), -1);
      for (size_t local = 0; local < block_indices.size(); local++)
      {
        const size_t model_index  = static_cast<size_t>(block_indices[local]);
        local_column[model_index] = static_cast<sunindextype>(local);
      }

      std::vector<sunindextype>& block_pointers = block_pointers_[block];
      std::vector<sunindextype>& block_columns  = block_columns_[block];
      std::vector<IdxT>&         block_entries  = block_entries_[block];
      block_pointers.assign(1, 0);
      block_columns.clear();
      block_entries.clear();

      auto*       csr  = evaluator->getCsrJacobian();
      const IdxT* rows = csr->getRowData();
      const IdxT* cols = csr->getColData();
      for (size_t local_row = 0; local_row < block_indices.size(); local_row++)
      {
        const IdxT row = block_indices[local_row];
        for (IdxT entry = rows[row]; entry < rows[row + 1]; entry++)
        {
          const size_t       model_column = static_cast<size_t>(cols[entry]);
          const sunindextype column       = local_column[model_column];
          if (column >= 0)
          {
            block_columns.push_back(column);
            block_entries.push_back(entry);
          }
        }
        block_pointers.push_back(static_cast<sunindextype>(block_entries.size()));
      }

      const sunindextype size    = static_cast<sunindextype>(block_indices.size());
      const sunindextype nonzero = static_cast<sunindextype>(block_entries.size());
      SUNMatrix          matrix  = SUNSparseMatrix(size, size, nonzero, CSR_MAT, context_);
      checkAllocation(matrix, "SUNSparseMatrix");
      return matrix;
    }

    /**
     * @brief Solves the algebraic equations at t0 for the algebraic variables.
     *
     * The differential variables are held fixed.
     *
     * @todo Reuse the solver objects across restarts. Move this to the Kinsol
     * wrapper once it takes a residual callback and a sparse Jacobian.
     */
    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::solveConsistentAlgebraic(RealT t0)
    {
      consistent_time_ = t0;
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
      const sunindextype unknowns = static_cast<sunindextype>(all_algebraic_indices_.size());

      N_Vector        u                 = nullptr;
      N_Vector        scale             = nullptr;
      SUNMatrix       jacobian          = nullptr;
      SUNLinearSolver linear_solver     = nullptr;
      void*           kinsol            = nullptr;
      long int        newton_iterations = 0;
      bool            solved            = false;

      // The solver objects are freed below whether or not the solve succeeds
      try
      {
        u = N_VNew_Serial(unknowns, context_);
        checkAllocation(u, "N_VNew_Serial");
        // TODO: remove scattering
        gather(model_->y(), all_algebraic_indices_, u);
        scale = N_VClone(u);
        checkAllocation(scale, "N_VClone");
        N_VConst(1.0, scale);

        jacobian      = createBlockMatrix(all_algebraic_indices_, algebraic_block_, t0);
        linear_solver = SUNLinSol_KLU(u, jacobian, context_);
        checkAllocation(linear_solver, "SUNLinSol_KLU");

        kinsol = KINCreate(context_);
        checkAllocation(kinsol, "KINCreate");
        checkOutput(KINInit(kinsol, ConsistentResidual, u), "KINInit");
        checkOutput(KINSetUserData(kinsol, this), "KINSetUserData");
        checkOutput(KINSetLinearSolver(kinsol, linear_solver, jacobian), "KINSetLinearSolver");
        checkOutput(KINSetJacFn(kinsol, ConsistentJacobian), "KINSetJacFn");
        checkOutput(KINSetMaxSetupCalls(kinsol, consistent_max_setup_calls_), "KINSetMaxSetupCalls");
        checkOutput(KINSetFuncNormTol(kinsol, consistent_tolerance_), "KINSetFuncNormTol");
        int strategy = KIN_NONE;
        if (consistent_line_search_)
        {
          strategy = KIN_LINESEARCH;
        }
        checkOutput(KINSol(kinsol, u, strategy, scale, scale), "KINSol");

        checkOutput(KINGetNumNonlinSolvIters(kinsol, &newton_iterations), "KINGetNumNonlinSolvIters");
        scatter(u, all_algebraic_indices_, model_->y());
        solved = true;
      }
      catch (const PartitionedException&)
      {
        // checkOutput and checkAllocation have logged the error
      }

      if (kinsol != nullptr)
      {
        KINFree(&kinsol);
      }
      if (linear_solver != nullptr)
      {
        SUNLinSolFree(linear_solver);
      }
      if (jacobian != nullptr)
      {
        SUNMatDestroy(jacobian);
      }
      if (scale != nullptr)
      {
        N_VDestroy(scale);
      }
      if (u != nullptr)
      {
        N_VDestroy(u);
      }
      if (!solved)
      {
        GridKit::Utilities::Logger::error()
            << "The consistent state solve at t = " << t0 << " failed.\n";
        throw PartitionedException("Partitioned cannot compute consistent algebraic variables");
      }

      GridKit::Utilities::Logger::misc()
          << "Consistent state at t = " << t0 << " after " << newton_iterations << " Newton iterations\n";
#endif
    }

    /**
     * @brief Recomputes the derivatives of the differential variables at t0.
     *
     * Each differential equation is linear in the derivative of its own variable.
     */
    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::computeConsistentDerivatives(RealT t0)
    {
      const size_t       full_size = static_cast<size_t>(model_->size());
      auto*              yp        = model_->yp().getData();
      std::vector<RealT> base_yp(yp, yp + full_size);
      model_->updateTime(t0, 0.0);
      checkOutput(model_->evaluateResidual(), "Evaluator::evaluateResidual");
      const RealT*       residual_data = model_->getResidual().getData();
      std::vector<RealT> base_residual(residual_data, residual_data + full_size);

      // Raising each derivative by one gives its coefficient in its own residual
      for (size_t partition = 0; partition < differential_indices_.size(); partition++)
      {
        for (size_t local = 0; local < differential_indices_[partition].size(); local++)
        {
          const size_t model_index  = static_cast<size_t>(differential_indices_[partition][local]);
          yp[model_index]          += 1.0;
        }
      }
      model_->yp().setDataUpdated();
      checkOutput(model_->evaluateResidual(), "Evaluator::evaluateResidual");
      residual_data = model_->getResidual().getData();
      // Solve each differential residual for its derivative
      for (size_t partition = 0; partition < differential_indices_.size(); partition++)
      {
        for (size_t local = 0; local < differential_indices_[partition].size(); local++)
        {
          const size_t index           = static_cast<size_t>(differential_indices_[partition][local]);
          const RealT  derivative_term = residual_data[index] - base_residual[index];
          if (derivative_term == 0.0)
          {
            GridKit::Utilities::Logger::error()
                << "The residual of differential variable " << index << " does not depend on its derivative.\n";
            throw PartitionedException("Partitioned cannot compute consistent derivatives");
          }
          yp[index] = base_yp[index] - base_residual[index] / derivative_term;
        }
      }
      model_->yp().setDataUpdated();
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::runSimulation(
        RealT                                     tf,
        RealT                                     dt_monitor,
        std::optional<std::function<void(RealT)>> step_callback)
    {
      const int steps  = getMonitorStepCount(tf, dt_monitor);
      RealT     tret   = t_init_;
      int       retval = 0;

      // Adaptive steps end exactly at tf, where an event may restart the solver
      if (time_step_ == 0)
      {
        checkOutput(ARKodeSetStopTime(solver_, tf), "ARKodeSetStopTime");
      }

      for (int step = 1; step <= steps; step++)
      {
        const RealT tout = getMonitorTime(tf, dt_monitor, step, steps);
        retval           = ARKodeEvolve(solver_, tout, y_, &tret, ARK_NORMAL);
        checkOutput(retval, "ARKodeEvolve");

        if (step_callback.has_value() || model_->monitoring())
        {
          updateModelState(tret);
          if (model_->monitoring())
          {
            model_->printMonitoredVariables();
          }
          if (step_callback.has_value())
          {
            (*step_callback)(tret);
          }
        }
      }
      updateModelState(tret);
      return retval;
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::freeSolver()
    {
      ARKodeFree(&solver_);
      SUNLinSolFree(algebraic_linear_solver_);
      algebraic_linear_solver_ = nullptr;
      for (auto& linear_solver : component_linear_solvers_)
      {
        SUNLinSolFree(linear_solver);
      }
      component_linear_solvers_.clear();
      if (algebraic_matrix_ != nullptr)
      {
        SUNMatDestroy(algebraic_matrix_);
        algebraic_matrix_ = nullptr;
      }
      for (auto& matrix : component_matrices_)
      {
        if (matrix != nullptr)
        {
          SUNMatDestroy(matrix);
        }
      }
      component_matrices_.clear();
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::deleteSimulation()
    {
      freeSolver();

      N_VDestroy(y_);
      N_VDestroy(yp_);
      y_  = nullptr;
      yp_ = nullptr;
      for (auto& vector : x_)
      {
        N_VDestroy(vector);
      }
      for (auto& vector : z_)
      {
        N_VDestroy(vector);
      }
      for (auto& vector : xp_)
      {
        N_VDestroy(vector);
      }
      for (auto& vector : zp_)
      {
        N_VDestroy(vector);
      }
      N_VDestroy(w_);
      N_VDestroy(wp_);
      x_.clear();
      z_.clear();
      xp_.clear();
      zp_.clear();
      w_  = nullptr;
      wp_ = nullptr;
      return 0;
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::setFixedStep(ScalarT time_step)
    {
      time_step_ = static_cast<RealT>(time_step);
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::setInitialStep(ScalarT time_step)
    {
      initial_step_ = static_cast<RealT>(time_step);
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::setTolerance(ScalarT rel_tol,
                                                  ScalarT abs_tol_override)
    {
      rel_tol_          = static_cast<RealT>(rel_tol);
      abs_tol_override_ = static_cast<RealT>(abs_tol_override);
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::setMaxSteps(IdxT max_steps)
    {
      max_steps_ = max_steps;
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::setMaxCouplingIterations(int max_iterations)
    {
      max_coupling_iterations_ = max_iterations;
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::setConsistentTolerance(ScalarT tolerance)
    {
      consistent_tolerance_ = static_cast<RealT>(tolerance);
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::setConsistentLineSearch(bool line_search)
    {
      consistent_line_search_ = line_search;
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::setConsistentMaxSetupCalls(long int max_setup_calls)
    {
      consistent_max_setup_calls_ = max_setup_calls;
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::validateAndBuildIndices()
    {
      const size_t size = static_cast<size_t>(model_->size());
      if (coupling_mask_.size() != size)
      {
        throw PartitionedException("Partitioned coupling mask size does not match the model");
      }
      if (partition_models_.size() != component_masks_.size())
      {
        throw PartitionedException("Partitioned requires one partition model per component mask");
      }
      const auto& tags = model_->tag();
      if (tags.size() != size)
      {
        throw PartitionedException("Partitioned requires one differentiability tag per model variable");
      }

      // TODO: remove most of this when model supports partitioning
      differential_indices_.assign(component_masks_.size(), {});
      algebraic_indices_.assign(component_masks_.size(), {});
      component_indices_.assign(component_masks_.size(), {});
      coupling_indices_.clear();
      all_algebraic_indices_.clear();
      std::vector<int> owners(size, 0);

      for (size_t partition = 0; partition < component_masks_.size(); partition++)
      {
        const auto& mask = component_masks_[partition];
        if (mask.size() != size)
        {
          throw PartitionedException("Partitioned component mask size does not match the model");
        }
        for (size_t index = 0; index < size; index++)
        {
          if (!mask[index])
          {
            continue;
          }
          owners[index]++;
          const auto model_index = static_cast<IdxT>(index);
          if (tags[index])
          {
            differential_indices_[partition].push_back(model_index);
          }
          else
          {
            algebraic_indices_[partition].push_back(model_index);
          }
        }
        if (differential_indices_[partition].empty() && algebraic_indices_[partition].empty())
        {
          throw PartitionedException("Partitioned component masks may not be empty");
        }
        component_indices_[partition] = differential_indices_[partition];
        component_indices_[partition].insert(component_indices_[partition].end(),
                                             algebraic_indices_[partition].begin(),
                                             algebraic_indices_[partition].end());
        // Partition models cannot report their offsets yet, so only sizes are checked
        EvaluatorT* partition_model = partition_models_[partition];
        if (partition_model == nullptr)
        {
          throw PartitionedException("Partitioned partition models may not be null");
        }
        if (partition_model != model_)
        {
          const size_t model_size = static_cast<size_t>(partition_model->size());
          if (model_size != component_indices_[partition].size())
          {
            throw PartitionedException("Partitioned partition model sizes must match the component masks");
          }
        }
        all_algebraic_indices_.insert(all_algebraic_indices_.end(),
                                      algebraic_indices_[partition].begin(),
                                      algebraic_indices_[partition].end());
      }

      for (size_t index = 0; index < size; index++)
      {
        if (coupling_mask_[index])
        {
          owners[index]++;
          if (tags[index])
          {
            throw PartitionedException("Partitioned coupling variables must be algebraic");
          }
          coupling_indices_.push_back(static_cast<IdxT>(index));
        }
        if (owners[index] != 1)
        {
          throw PartitionedException("Partitioned masks must cover every model index exactly once");
        }
      }
      if (coupling_indices_.empty())
      {
        throw PartitionedException("Partitioned requires at least one coupling variable");
      }
      all_algebraic_indices_.insert(all_algebraic_indices_.end(),
                                    coupling_indices_.begin(),
                                    coupling_indices_.end());

      // Each partition model reads w from its own external variables
      std::vector<size_t> coupling_positions(size, size);
      for (size_t position = 0; position < coupling_indices_.size(); position++)
      {
        coupling_positions[static_cast<size_t>(coupling_indices_[position])] = position;
      }
      external_positions_.assign(partition_models_.size(), {});
      partition_externals_ = true;
      for (size_t partition = 0; partition < partition_models_.size(); partition++)
      {
        EvaluatorT*              partition_model = partition_models_[partition];
        const std::vector<IdxT>* external        = partition_model->getExternalIndices();
        if (partition_model == model_ || external == nullptr)
        {
          partition_externals_ = false;
          continue;
        }
        for (const IdxT index : *external)
        {
          const size_t position = coupling_positions[static_cast<size_t>(index)];
          if (position == size)
          {
            throw PartitionedException("Partition models may read only coupling variables from outside");
          }
          external_positions_[partition].push_back(position);
        }
      }

      // One block per partition plus one for all algebraic variables
      algebraic_block_ = component_masks_.size();
      block_pointers_.assign(algebraic_block_ + 1, {});
      block_columns_.assign(algebraic_block_ + 1, {});
      block_entries_.assign(algebraic_block_ + 1, {});
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::allocateStateVectors()
    {
      const size_t partitions = component_masks_.size();
      x_.resize(partitions, nullptr);
      z_.resize(partitions, nullptr);
      xp_.resize(partitions, nullptr);
      zp_.resize(partitions, nullptr);
      for (size_t partition = 0; partition < partitions; partition++)
      {
        x_[partition] = N_VNew_Serial(
            static_cast<sunindextype>(differential_indices_[partition].size()), context_);
        z_[partition] = N_VNew_Serial(
            static_cast<sunindextype>(algebraic_indices_[partition].size()), context_);
        checkAllocation(x_[partition], "N_VNew_Serial");
        checkAllocation(z_[partition], "N_VNew_Serial");
        xp_[partition] = N_VClone(x_[partition]);
        zp_[partition] = N_VClone(z_[partition]);
        checkAllocation(xp_[partition], "N_VClone");
        checkAllocation(zp_[partition], "N_VClone");
      }
      w_ = N_VNew_Serial(static_cast<sunindextype>(coupling_indices_.size()), context_);
      checkAllocation(w_, "N_VNew_Serial");
      wp_ = N_VClone(w_);
      checkAllocation(wp_, "N_VClone");

      y_  = PDAEStepManyVector(x_.data(), z_.data(), w_, static_cast<int>(partitions));
      yp_ = PDAEStepManyVector(xp_.data(), zp_.data(), wp_, static_cast<int>(partitions));
      checkAllocation(y_, "PartitionedManyVector");
      checkAllocation(yp_, "PartitionedManyVector");
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::createSolver(RealT t0)
    {
      // A restart replaces the solver from the previous segment
      freeSolver();

      solver_ = PDAEStepCreate(ComponentResidual, AlgebraicResidual, t0, y_, yp_, static_cast<int>(component_masks_.size()), context_);
      checkAllocation(solver_, "PartitionedCreate");
      checkOutput(ARKodeSetUserData(solver_, this), "ARKodeSetUserData");
      if (time_step_ == 0)
      {
        // PDAEStep has no initial step estimate
        checkOutput(ARKodeSetInitStep(solver_, initial_step_), "ARKodeSetInitStep");
      }
      else
      {
        checkOutput(ARKodeSetFixedStep(solver_, time_step_), "ARKodeSetFixedStep");
      }
      checkOutput(ARKodeSetMaxNumSteps(solver_, static_cast<long int>(max_steps_)),
                  "ARKodeSetMaxNumSteps");
      checkOutput(PDAEStepSetMaxNonlinIters(solver_, max_coupling_iterations_),
                  "PartitionedSetMaxNonlinIters");
      checkOutput(PDAEStepSetAdvancePartitionsFn(solver_, AdvancePartitions),
                  "PartitionedSetAdvancePartitionsFn");

      N_Vector algebraic_template = nullptr;
      checkOutput(PDAEStepGetAlgebraicVectorTemplate(solver_, &algebraic_template),
                  "PartitionedGetAlgebraicVectorTemplate");
      if (use_direct_)
      {
        algebraic_matrix_        = createBlockMatrix(all_algebraic_indices_, algebraic_block_, t0);
        algebraic_linear_solver_ = createManyVectorSchur(algebraic_template, algebraic_matrix_, context_);
      }
      else
      {
        const int algebraic_maxl = static_cast<int>(N_VGetLength(algebraic_template));
        algebraic_linear_solver_ =
            SUNLinSol_SPGMR(algebraic_template, SUN_PREC_NONE, algebraic_maxl, context_);
      }
      checkAllocation(algebraic_linear_solver_, "SUNLinSol");
      checkOutput(PDAEStepSetLinearSolver(solver_, algebraic_linear_solver_, algebraic_matrix_),
                  "PartitionedSetLinearSolver");

      configurePartitionSolvers(t0);
      configureTolerances();
      if (use_direct_)
      {
        checkOutput(PDAEStepSetPartitionJacobian(solver_, ComponentJacobian),
                    "PartitionedSetPartitionJacobian");
        checkOutput(PDAEStepSetCouplingJacobian(solver_, AlgebraicJacobian),
                    "PartitionedSetCouplingJacobian");
      }
      else if (model_->hasJacobian())
      {
        checkOutput(PDAEStepSetPartitionJacTimes(solver_, ComponentJacTimes),
                    "PartitionedSetPartitionJacTimes");
        checkOutput(PDAEStepSetCouplingJacTimes(solver_, AlgebraicJacTimes),
                    "PartitionedSetCouplingJacTimes");
      }
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::configurePartitionSolvers(RealT t0)
    {
      const size_t partitions = component_masks_.size();
      component_linear_solvers_.resize(partitions, nullptr);
      component_matrices_.assign(partitions, nullptr);
      for (size_t partition = 0; partition < partitions; partition++)
      {
        N_Vector vector_template = nullptr;
        void*    ida_memory      = nullptr;
        checkOutput(PDAEStepGetPartitionVectorTemplate(
                        solver_, static_cast<int>(partition), &vector_template),
                    "PartitionedGetPartitionVectorTemplate");
        if (use_direct_)
        {
          component_matrices_[partition]       = createBlockMatrix(component_indices_[partition], partition, t0);
          component_linear_solvers_[partition] = createManyVectorKlu(vector_template, component_matrices_[partition], context_);
        }
        else
        {
          const int component_maxl = static_cast<int>(N_VGetLength(vector_template));
          component_linear_solvers_[partition] =
              SUNLinSol_SPGMR(vector_template, SUN_PREC_NONE, component_maxl, context_);
        }
        checkAllocation(component_linear_solvers_[partition], "SUNLinSol");
        checkOutput(PDAEStepGetPartitionIntegrator(
                        solver_, static_cast<int>(partition), &ida_memory),
                    "PartitionedGetPartitionIntegrator");
        checkOutput(IDASetLinearSolver(ida_memory,
                                       component_linear_solvers_[partition],
                                       component_matrices_[partition]),
                    "IDASetLinearSolver");

        N_Vector id = N_VClone(vector_template);
        checkAllocation(id, "N_VClone");
        N_VConst(0.0, id);
        N_VConst(1.0, N_VGetSubvector_ManyVector(id, 0));
        checkOutput(IDASetId(ida_memory, id), "IDASetId");
        N_VDestroy(id);
        // The coupled solve sets z after each outer step, so only x enters the error test
        checkOutput(IDASetSuppressAlg(ida_memory, SUNTRUE), "IDASetSuppressAlg");
      }
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::configureTolerances()
    {
      if (abs_tol_override_ > 0)
      {
        checkOutput(ARKodeSStolerances(solver_, rel_tol_, abs_tol_override_),
                    "ARKodeSStolerances");
        for (size_t partition = 0; partition < component_masks_.size(); partition++)
        {
          void* ida_memory = nullptr;
          checkOutput(PDAEStepGetPartitionIntegrator(
                          solver_, static_cast<int>(partition), &ida_memory),
                      "PartitionedGetPartitionIntegrator");
          checkOutput(IDASStolerances(ida_memory, rel_tol_, abs_tol_override_),
                      "IDASStolerances");
        }
        return;
      }

      checkOutput(model_->setAbsoluteTolerance(rel_tol_),
                  "Evaluator::setAbsoluteTolerance");
      N_Vector absolute_tolerance = N_VClone(y_);
      checkAllocation(absolute_tolerance, "N_VClone");
      for (size_t partition = 0; partition < component_masks_.size(); partition++)
      {
        gather(model_->absoluteTolerance(), differential_indices_[partition], PDAEStepGetDifferentialSubvector(absolute_tolerance, static_cast<int>(partition)));
        gather(model_->absoluteTolerance(), algebraic_indices_[partition], PDAEStepGetAlgebraicSubvector(absolute_tolerance, static_cast<int>(partition)));
      }
      gather(model_->absoluteTolerance(), coupling_indices_, PDAEStepGetCouplingSubvector(absolute_tolerance));
      checkOutput(ARKodeSVtolerances(solver_, rel_tol_, absolute_tolerance),
                  "ARKodeSVtolerances");

      for (size_t partition = 0; partition < component_masks_.size(); partition++)
      {
        void*    ida_memory      = nullptr;
        N_Vector vector_template = nullptr;
        checkOutput(PDAEStepGetPartitionIntegrator(
                        solver_, static_cast<int>(partition), &ida_memory),
                    "PartitionedGetPartitionIntegrator");
        checkOutput(PDAEStepGetPartitionVectorTemplate(
                        solver_, static_cast<int>(partition), &vector_template),
                    "PartitionedGetPartitionVectorTemplate");
        N_Vector local_tolerance = N_VClone(vector_template);
        checkAllocation(local_tolerance, "N_VClone");
        gather(model_->absoluteTolerance(), differential_indices_[partition], N_VGetSubvector_ManyVector(local_tolerance, 0));
        gather(model_->absoluteTolerance(), algebraic_indices_[partition], N_VGetSubvector_ManyVector(local_tolerance, 1));
        checkOutput(IDASVtolerances(ida_memory, rel_tol_, local_tolerance),
                    "IDASVtolerances");
        N_VDestroy(local_tolerance);
      }
      N_VDestroy(absolute_tolerance);
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::ComponentResidual(
        int partition, RealT t, N_Vector y, N_Vector w, N_Vector yp, N_Vector residual, void* user_data)
    {
      try
      {
        return static_cast<Partitioned*>(user_data)->componentResidual(
            partition, t, y, w, yp, residual);
      }
      catch (...)
      {
        return -1;
      }
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::ComponentJacTimes(
        int partition, RealT t, N_Vector y, N_Vector w, N_Vector yp, N_Vector, N_Vector v, N_Vector Jv, RealT cj, void* user_data, N_Vector, N_Vector)
    {
      try
      {
        return static_cast<Partitioned*>(user_data)->componentJacTimes(
            partition, t, cj, y, w, yp, v, Jv);
      }
      catch (...)
      {
        return -1;
      }
    }

    /**
     * @brief Advances every partition over one outer step.
     *
     * Each partition reads w(t) from its own storage and writes only its own
     * rows, so the partitions advance in parallel. Otherwise, or when
     * matrix-free products share the full model Jacobian, they advance in order.
     */
    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::AdvancePartitions(void* arkode_mem, int partitions, void* user_data)
    {
      auto* solver = static_cast<Partitioned*>(user_data);
      solver->model_->y().setDataUpdated();
      solver->model_->yp().setDataUpdated();

      std::vector<int> status(static_cast<size_t>(partitions), 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if (solver->use_direct_ && solver->partition_externals_)
#endif
      for (int partition = 0; partition < partitions; partition++)
      {
        status[static_cast<size_t>(partition)] = PDAEStepAdvancePartition(arkode_mem, partition);
      }
      return *std::min_element(status.begin(), status.end());
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::AlgebraicResidual(
        RealT t, N_Vector y, N_Vector w, N_Vector residual, void* user_data)
    {
      try
      {
        return static_cast<Partitioned*>(user_data)->algebraicResidual(t, y, w, residual);
      }
      catch (...)
      {
        return -1;
      }
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::ComponentJacobian(
        int partition, RealT t, RealT cj, N_Vector y, N_Vector w, N_Vector yp, N_Vector, SUNMatrix jacobian, void* user_data)
    {
      try
      {
        return static_cast<Partitioned*>(user_data)->componentJacobian(
            partition, t, cj, y, w, yp, jacobian);
      }
      catch (...)
      {
        GridKit::Utilities::Logger::error() << "Partitioned::ComponentJacobian caught an exception.\n";
        return -1;
      }
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::AlgebraicJacobian(
        RealT t, N_Vector y, N_Vector w, SUNMatrix jacobian, void* user_data)
    {
      try
      {
        return static_cast<Partitioned*>(user_data)->algebraicJacobian(t, y, w, jacobian);
      }
      catch (...)
      {
        GridKit::Utilities::Logger::error() << "Partitioned::AlgebraicJacobian caught an exception.\n";
        return -1;
      }
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::ConsistentResidual(N_Vector u, N_Vector residual, void* user_data)
    {
      try
      {
        return static_cast<Partitioned*>(user_data)->consistentResidual(u, residual);
      }
      catch (...)
      {
        GridKit::Utilities::Logger::error() << "Partitioned::ConsistentResidual caught an exception.\n";
        return -1;
      }
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::ConsistentJacobian(
        N_Vector u, N_Vector, SUNMatrix jacobian, void* user_data, N_Vector, N_Vector)
    {
      try
      {
        return static_cast<Partitioned*>(user_data)->consistentJacobian(u, jacobian);
      }
      catch (...)
      {
        GridKit::Utilities::Logger::error() << "Partitioned::ConsistentJacobian caught an exception.\n";
        return -1;
      }
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::AlgebraicJacTimes(
        RealT t, N_Vector y, N_Vector w, N_Vector v, N_Vector Jv, void* user_data, N_Vector)
    {
      try
      {
        return static_cast<Partitioned*>(user_data)->algebraicJacTimes(t, y, w, v, Jv);
      }
      catch (...)
      {
        return -1;
      }
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::componentResidual(
        int partition, RealT t, N_Vector y, N_Vector w, N_Vector yp, N_Vector residual)
    {
      const auto  part      = static_cast<size_t>(partition);
      EvaluatorT* evaluator = partition_models_[part];
      // TODO: remove scattering
      scatterComponentState(partition, y, yp);
      scatterCoupling(partition, w);
      evaluator->updateTime(t, 0.0);
      const int retval = evaluator->evaluateResidual();
      if (retval != 0)
      {
        return retval;
      }
      // A partition model writes its rows into the full model's residual storage
      gather(model_->getResidual(), differential_indices_[part], N_VGetSubvector_ManyVector(residual, 0));
      gather(model_->getResidual(), algebraic_indices_[part], N_VGetSubvector_ManyVector(residual, 1));
      return 0;
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::componentJacTimes(
        int partition, RealT t, RealT cj, N_Vector y, N_Vector w, N_Vector yp, N_Vector v, N_Vector Jv)
    {
      const auto part = static_cast<size_t>(partition);
      // TODO: remove scattering
      scatterComponentState(partition, y, yp);
      // The full model copies w into the partition models
      scatterValues(w, coupling_indices_, model_->y().getData());
      model_->updateTime(t, cj);
      const int retval = evaluateJacobianIfChanged(t, cj);
      if (retval != 0)
      {
        return retval;
      }
      multiplyMaskedJacobian(component_indices_[part], v, Jv);
      return 0;
    }

    /**
     * @brief Evaluates the model Jacobian unless the last evaluation used the same point.
     *
     * The linear solver requests many products at one Newton point.
     */
    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::evaluateJacobianIfChanged(RealT t, RealT cj)
    {
      const size_t full_size = static_cast<size_t>(model_->size());
      const RealT* y         = model_->y().getData();
      const RealT* yp        = model_->yp().getData();

      bool unchanged = jacobian_is_current_ && t == jacobian_time_ && cj == jacobian_cj_;
      for (size_t index = 0; unchanged && index < full_size; index++)
      {
        unchanged = y[index] == jacobian_y_[index] && yp[index] == jacobian_yp_[index];
      }

      int retval = 0;
      if (!unchanged)
      {
        retval               = model_->evaluateJacobian();
        jacobian_is_current_ = retval == 0;
        jacobian_time_       = t;
        jacobian_cj_         = cj;
        jacobian_y_.assign(y, y + full_size);
        jacobian_yp_.assign(yp, yp + full_size);
      }
      return retval;
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::algebraicResidual(
        RealT t, N_Vector y, N_Vector w, N_Vector residual)
    {
      // TODO: remove scattering
      scatterAlgebraicState(y, w);
      model_->updateTime(t, 0.0);
      const int retval = model_->evaluateResidual();
      if (retval != 0)
      {
        return retval;
      }
      for (size_t partition = 0; partition < algebraic_indices_.size(); partition++)
      {
        auto subvector = N_VGetSubvector_ManyVector(
            residual, static_cast<sunindextype>(partition));
        gather(model_->getResidual(), algebraic_indices_[partition], subvector);
      }
      gather(model_->getResidual(), coupling_indices_, N_VGetSubvector_ManyVector(residual, static_cast<sunindextype>(algebraic_indices_.size())));
      return 0;
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::algebraicJacTimes(
        RealT t, N_Vector y, N_Vector w, N_Vector v, N_Vector Jv)
    {
      // TODO: remove scattering
      scatterAlgebraicState(y, w);
      model_->updateTime(t, 0.0);
      const int retval = evaluateJacobianIfChanged(t, 0.0);
      if (retval != 0)
      {
        return retval;
      }
      multiplyMaskedJacobian(all_algebraic_indices_, v, Jv);
      return 0;
    }

    /**
     * @brief Writes one partition's state into the model.
     *
     * Partitions advance in parallel, so this writes values only.
     * AdvancePartitions marks the model vectors updated.
     */
    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::scatterComponentState(int partition, N_Vector y, N_Vector yp)
    {
      const auto part    = static_cast<size_t>(partition);
      ScalarT*   y_data  = model_->y().getData();
      ScalarT*   yp_data = model_->yp().getData();
      scatterValues(N_VGetSubvector_ManyVector(y, 0), differential_indices_[part], y_data);
      scatterValues(N_VGetSubvector_ManyVector(y, 1), algebraic_indices_[part], y_data);
      scatterValues(N_VGetSubvector_ManyVector(yp, 0), differential_indices_[part], yp_data);
      scatterValues(N_VGetSubvector_ManyVector(yp, 1), algebraic_indices_[part], yp_data);
    }

    /**
     * @brief Writes w where one partition model reads it.
     *
     * Partitions at different times read w from their own storage.
     */
    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::scatterCoupling(int partition, N_Vector w)
    {
      if (!partition_externals_)
      {
        scatterValues(w, coupling_indices_, model_->y().getData());
        return;
      }
      const auto   part      = static_cast<size_t>(partition);
      const auto&  positions = external_positions_[part];
      const RealT* w_data    = N_VGetArrayPointer(w);
      VectorT*     external  = partition_models_[part]->externalVariables();
      ScalarT*     data      = external->getData();
      for (size_t local = 0; local < positions.size(); local++)
      {
        data[local] = w_data[positions[local]];
      }
      external->setDataUpdated();
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::scatterFullState(N_Vector y)
    {
      // TODO: remove scattering
      for (size_t partition = 0; partition < component_masks_.size(); partition++)
      {
        scatter(PDAEStepGetDifferentialSubvector(y, static_cast<int>(partition)),
                differential_indices_[partition],
                model_->y());
        scatter(PDAEStepGetAlgebraicSubvector(y, static_cast<int>(partition)),
                algebraic_indices_[partition],
                model_->y());
      }
      scatter(PDAEStepGetCouplingSubvector(y), coupling_indices_, model_->y());
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::scatterAlgebraicState(N_Vector y, N_Vector w)
    {
      // TODO: remove scattering
      for (size_t partition = 0; partition < component_masks_.size(); partition++)
      {
        scatter(PDAEStepGetDifferentialSubvector(y, static_cast<int>(partition)),
                differential_indices_[partition],
                model_->y());
        scatter(PDAEStepGetAlgebraicSubvector(y, static_cast<int>(partition)),
                algebraic_indices_[partition],
                model_->y());
      }
      scatter(w, coupling_indices_, model_->y());
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::multiplyMaskedJacobian(
        const std::vector<IdxT>& indices, N_Vector v, N_Vector Jv)
    {
      // TODO: remove masking
      std::vector<RealT> global_v(static_cast<size_t>(model_->size()), 0.0);
      size_t             position   = 0;
      const auto         subvectors = N_VGetNumSubvectors_ManyVector(v);
      for (sunindextype sub = 0; sub < subvectors; sub++)
      {
        N_Vector     serial = N_VGetSubvector_ManyVector(v, sub);
        const auto   length = static_cast<size_t>(N_VGetLength(serial));
        const RealT* data   = N_VGetArrayPointer(serial);
        for (size_t local = 0; local < length; local++)
        {
          global_v[static_cast<size_t>(indices[position++])] = data[local];
        }
      }

      auto* jacobian = model_->getCsrJacobian();
      if (jacobian == nullptr)
      {
        throw PartitionedException("Evaluator reported a Jacobian but returned null");
      }
      const IdxT*        rows = jacobian->getRowData();
      const IdxT*        cols = jacobian->getColData();
      const RealT*       vals = jacobian->getValues();
      std::vector<RealT> result(indices.size(), 0.0);
      for (size_t local_row = 0; local_row < indices.size(); local_row++)
      {
        const IdxT row = indices[local_row];
        for (IdxT entry = rows[row]; entry < rows[row + 1]; entry++)
        {
          result[local_row] += vals[entry] * global_v[static_cast<size_t>(cols[entry])];
        }
      }

      position                     = 0;
      const auto output_subvectors = N_VGetNumSubvectors_ManyVector(Jv);
      for (sunindextype sub = 0; sub < output_subvectors; sub++)
      {
        N_Vector   serial = N_VGetSubvector_ManyVector(Jv, sub);
        const auto length = static_cast<size_t>(N_VGetLength(serial));
        RealT*     data   = N_VGetArrayPointer(serial);
        for (size_t local = 0; local < length; local++)
        {
          data[local] = result[position++];
        }
      }
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::updateModelState(RealT t)
    {
      // TODO: significant updates once the model supports partitioning
      scatterFullState(y_);
      for (size_t partition = 0; partition < component_masks_.size(); partition++)
      {
        void*    ida_memory = nullptr;
        N_Vector current_yp = nullptr;
        checkOutput(PDAEStepGetPartitionIntegrator(
                        solver_, static_cast<int>(partition), &ida_memory),
                    "PartitionedGetPartitionIntegrator");
        checkOutput(IDAGetCurrentYp(ida_memory, &current_yp), "IDAGetCurrentYp");
        // IDA does not publish its current derivative vector until its first
        // evolve call.  Monitoring at the initial time must therefore use the
        // derivative ManyVector supplied to PDAEStepCreate.
        if (current_yp == nullptr)
        {
          scatter(PDAEStepGetDifferentialSubvector(
                      yp_, static_cast<int>(partition)),
                  differential_indices_[partition],
                  model_->yp());
          scatter(PDAEStepGetAlgebraicSubvector(
                      yp_, static_cast<int>(partition)),
                  algebraic_indices_[partition],
                  model_->yp());
        }
        else
        {
          scatter(N_VGetSubvector_ManyVector(current_yp, 0),
                  differential_indices_[partition],
                  model_->yp());
          scatter(N_VGetSubvector_ManyVector(current_yp, 1),
                  algebraic_indices_[partition],
                  model_->yp());
        }
      }
      auto* derivative = model_->yp().getData();
      for (const IdxT index : coupling_indices_)
      {
        derivative[index] = 0.0;
      }
      model_->yp().setDataUpdated();
      model_->updateTime(t, 0.0);
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::gather(
        const VectorT& source, const std::vector<IdxT>& indices, N_Vector destination) const
    {
      const ScalarT* source_data      = source.getData();
      RealT*         destination_data = N_VGetArrayPointer(destination);
      for (size_t local = 0; local < indices.size(); local++)
      {
        destination_data[local] = static_cast<RealT>(source_data[indices[local]]);
      }
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::scatter(
        N_Vector source, const std::vector<IdxT>& indices, VectorT& destination) const
    {
      scatterValues(source, indices, destination.getData());
      destination.setDataUpdated();
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::scatterValues(
        N_Vector source, const std::vector<IdxT>& indices, ScalarT* destination) const
    {
      const RealT* source_data = N_VGetArrayPointer(source);
      for (size_t local = 0; local < indices.size(); local++)
      {
        destination[indices[local]] = static_cast<ScalarT>(source_data[local]);
      }
    }

    template <class ScalarT, typename IdxT>
    PartitionedStats Partitioned<ScalarT, IdxT>::getStats() const
    {
      PartitionedStats stats;
      checkOutput(ARKodeGetNumSteps(solver_, &stats.num_steps_),
                  "ARKodeGetNumSteps");
      checkOutput(PDAEStepGetNumLinSolvSetups(
                      solver_, &stats.num_coupling_linear_setups_),
                  "PartitionedGetNumLinSolvSetups");
      checkOutput(PDAEStepGetNonlinSolvStats(
                      solver_, &stats.num_coupling_nonlinear_iters_, &stats.num_coupling_nonlinear_failures_),
                  "PartitionedGetNonlinSolvStats");
      for (size_t partition = 0; partition < component_masks_.size(); partition++)
      {
        void*    ida_memory           = nullptr;
        long int nonlinear_iterations = 0;
        long int nonlinear_failures   = 0;
        long int value                = 0;
        checkOutput(PDAEStepGetPartitionIntegrator(
                        solver_, static_cast<int>(partition), &ida_memory),
                    "PartitionedGetPartitionIntegrator");
        checkOutput(IDAGetNumResEvals(ida_memory, &value), "IDAGetNumResEvals");
        stats.num_component_residual_evals_ += value;
        checkOutput(IDAGetNumLinSolvSetups(ida_memory, &value),
                    "IDAGetNumLinSolvSetups");
        stats.num_component_linear_setups_ += value;
        checkOutput(IDAGetNumErrTestFails(ida_memory, &value),
                    "IDAGetNumErrTestFails");
        stats.num_component_error_test_fails_ += value;
        checkOutput(IDAGetNonlinSolvStats(ida_memory, &nonlinear_iterations, &nonlinear_failures),
                    "IDAGetNonlinSolvStats");
        stats.num_component_nonlinear_iters_    += nonlinear_iterations;
        stats.num_component_nonlinear_failures_ += nonlinear_failures;
      }
      return stats;
    }

    template <class ScalarT, typename IdxT>
    int Partitioned<ScalarT, IdxT>::getMonitorStepCount(RealT tf,
                                                        RealT dt_monitor) const
    {
      if (dt_monitor <= 0.0)
      {
        return 1;
      }
      const RealT estimate = (tf - t_init_) / dt_monitor;
      const RealT epsilon  = std::numeric_limits<RealT>::epsilon()
                            * std::max({std::abs(t_init_), std::abs(tf), RealT(1.0)})
                            / dt_monitor;
      return static_cast<int>(std::ceil(estimate - epsilon));
    }

    template <class ScalarT, typename IdxT>
    typename Partitioned<ScalarT, IdxT>::RealT
    Partitioned<ScalarT, IdxT>::getMonitorTime(RealT tf, RealT dt_monitor, int step, int steps) const
    {
      return step == steps ? tf : std::fma(static_cast<RealT>(step), dt_monitor, t_init_);
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::checkOutput(int         retval,
                                                 const char* function_name)
    {
      if (retval < 0)
      {
        GridKit::Utilities::Logger::error()
            << function_name << " failed with flag " << retval << ".\n";
        throw PartitionedException(std::string(function_name) + " failed");
      }
    }

    template <class ScalarT, typename IdxT>
    void Partitioned<ScalarT, IdxT>::checkAllocation(
        const void* pointer, const char* function_name)
    {
      if (pointer == nullptr)
      {
        GridKit::Utilities::Logger::error()
            << function_name << " returned a null pointer.\n";
        throw PartitionedException(std::string(function_name) + " failed");
      }
    }

    template class Partitioned<sunrealtype, long int>;
    template class Partitioned<sunrealtype, int>;
    template class Partitioned<sunrealtype, size_t>;
  } // namespace Sundials
} // namespace AnalysisManager
