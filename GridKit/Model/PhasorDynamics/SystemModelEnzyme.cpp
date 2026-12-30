#include "SystemModelImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Check components for Jacobian availability
     *
     * @return true
     * @return false
     */
    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::hasJacobian()
    {
      bool has_jacobian = true;
      for (const auto& component : components_)
      {
        has_jacobian = has_jacobian && component->hasJacobian();
      }

      for (const auto& bus : buses_)
      {
        has_jacobian = has_jacobian && bus->hasJacobian();
      }

      for (const auto& subsystem : subsystems_)
      {
        has_jacobian = has_jacobian && subsystem->hasJacobian();
      }

      if (!has_jacobian && parent_ == nullptr)
      {
        Log::warning() << "GridKit was built with Enzyme, but some models "
                          "don't have Jacobians available. "
                          "Falling back to dense Jacobians in PhasorDynamics.\n";
      }

      return has_jacobian;
    }

    /**
     * @brief Evaluate bus and device COO Jacobians, including subsystems.
     *
     * @return The first nonzero status, or 0 on success.
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateCooJacobians()
    {
      // Each device gathers current inputs. Refresh published values before
      // differentiating consumers, even without a preceding residual call.
      for (const auto& level : levels_)
      {
        for (auto* sum : level.currents)
        {
          sum->evaluate();
        }
        for (auto* component : level.components)
        {
          const int status = component->evaluateJacobian();
          if (status != 0)
          {
            return status;
          }
        }
        for (auto* producer : level.producers)
        {
          const int status = producer->evaluateResidual();
          if (status != 0)
          {
            return status;
          }
        }
      }

      for (const auto& bus : buses_)
      {
        const int status = bus->evaluateJacobian();
        if (status != 0)
        {
          return status;
        }
      }

      for (const auto& subsystem : subsystems_)
      {
        const int status = subsystem->evaluateCooJacobians();
        if (status != 0)
        {
          return status;
        }
      }
      return 0;
    }

    /**
     * @brief Evaluate system Jacobian using component-level Jacobians.
     *
     * - Evaluate component-level Jacobians (stored as CooMatrixT), including subsystems'.
     * - If not already constructed, construct system-level Jacobian.
     *   This used a system-level CooMatrix to deduplicate and sort the sparsity pattern.
     * - If already constructed, reset Jacobian values to zero and accumulate contributions.
     *
     * A subsystem assembles its Jacobian in global indices. Its external buses
     * precede its own variables, so the Jacobian size is offset() + size().
     * Entries on external buses come from its devices only, not from the
     * external buses.
     *
     * @pre The top-level system is allocated.
     *
     * @return 0 on success
     */
    template <typename scalar_type, typename index_type>
    int SystemModel<scalar_type, index_type>::evaluateJacobian()
    {
      const int status = evaluateCooJacobians();
      if (status != 0)
      {
        return status;
      }

      if (csr_jac_ == nullptr)
      {
        const IdxT                n = offset_ + size_;
        std::vector<CooMatrixT*>  blocks;
        std::vector<SystemModel*> systems{this};
        for (size_t k = 0; k < systems.size(); ++k)
        {
          SystemModel* system = systems[k];
          systems.insert(systems.end(), system->subsystems_.begin(), system->subsystems_.end());
          for (auto* component : system->components_)
          {
            if (auto* block = component->getCooJacobian())
            {
              blocks.push_back(block);
            }
          }
          for (auto* bus : system->buses_)
          {
            if (auto* block = bus->getCooJacobian())
            {
              blocks.push_back(block);
            }
          }
        }

        // Rows beyond the solver variables describe derivatives of computed
        // signals. Substitute them into consumer columns by the chain rule.
        std::map<IdxT, std::vector<std::pair<IdxT, const RealT*>>> signals;
        for (auto* block : blocks)
        {
          const auto* rows = block->getRowData();
          for (IdxT i = 0; i < block->getNnz(); ++i)
          {
            if (rows[i] >= n)
            {
              signals[rows[i]].emplace_back(block->getColData()[i], block->getValues() + i);
            }
          }
        }

        // Each component reuses its COO buffers until the next allocation.
        // Cache the factors once so subsequent evaluations only update values.
        jacobian_factors_.clear();
        jacobian_offsets_.clear();
        std::vector<IdxT>         rows;
        std::vector<IdxT>         columns;
        std::vector<const RealT*> factors;
        auto                      append = [&](auto& self, IdxT row, IdxT col, const RealT* value) -> void
        {
          factors.push_back(value);
          if (col < n)
          {
            rows.push_back(row);
            columns.push_back(col);
            jacobian_factors_.insert(jacobian_factors_.end(), factors.begin(), factors.end());
            jacobian_offsets_.push_back(jacobian_factors_.size());
          }
          else
          {
            for (const auto& [input, derivative] : signals[col])
            {
              self(self, row, input, derivative);
            }
          }
          factors.pop_back();
        };

        for (auto* block : blocks)
        {
          const auto* r = block->getRowData();
          const auto* c = block->getColData();
          const auto* v = block->getValues();
          for (IdxT i = 0; i < block->getNnz(); ++i)
          {
            if (r[i] < n)
            {
              append(append, r[i], c[i], v + i);
            }
          }
        }

        const auto nnz_dup  = static_cast<IdxT>(rows.size());
        auto*      rows_dup = new IdxT[rows.size()];
        auto*      cols_dup = new IdxT[rows.size()];
        auto*      vals_dup = new RealT[rows.size()]{};
        std::copy(rows.begin(), rows.end(), rows_dup);
        std::copy(columns.begin(), columns.end(), cols_dup);
        CooMatrixT jac(n, n, nnz_dup, &rows_dup, &cols_dup, &vals_dup);

        // Populate CSR data with sort and deduplicate
        IdxT* row_ptrs = jac.getCsrRowData();

        // Deduplicated nnz
        nnz_ = jac.getNnz();

        // Allocate cols/vals with deduplicated nnz
        IdxT*  cols = new IdxT[static_cast<size_t>(nnz_)];
        RealT* vals = new RealT[static_cast<size_t>(nnz_)];

        std::copy(jac.getColData(), jac.getColData() + nnz_, cols);

        // Create the CSR Jacobian
        csr_jac_ = new CsrMatrixT(n, n, nnz_, &row_ptrs, &cols, &vals);

        const IdxT* map_to_sorted = jac.getMapToSorted();
        const IdxT* map_to_dedup  = jac.getMapToDeduplicated();

        // Build a mapping from original COO index to CSR index
        map_to_csr_ = new IdxT[static_cast<size_t>(nnz_dup)];
        for (IdxT i = 0; i < nnz_dup; ++i)
        {
          map_to_csr_[map_to_sorted[i]] = map_to_dedup[i];
        }
      }

      RealT* vals = csr_jac_->getValues();
      std::fill_n(vals, nnz_, ZERO<RealT>);
      size_t k = 0;
      for (size_t i = 0; i < jacobian_offsets_.size(); ++i)
      {
        RealT value = *jacobian_factors_[k++];
        while (k < jacobian_offsets_[i])
        {
          value *= *jacobian_factors_[k++];
        }
        vals[map_to_csr_[i]] += value;
      }

      return 0;
    }

    // Available template instantiations
    // template class SystemModel<double, long int>;
    template class SystemModel<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
