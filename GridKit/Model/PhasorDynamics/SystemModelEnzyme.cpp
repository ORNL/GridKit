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

      if (!has_jacobian && !is_subsystem_)
      {
        Log::warning() << "GridKit was built with Enzyme, but some models "
                          "don't have Jacobians available. "
                          "Falling back to dense Jacobians in PhasorDynamics.\n";
      }

      return has_jacobian;
    }

    /**
     * @brief Evaluate the COO Jacobians of buses and devices, including
     * subsystems'
     *
     * Buses, components and subsystems write only their own COO Jacobians,
     * so they are evaluated in parallel.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::evaluateCooJacobians()
    {
      const auto num_buses = buses_.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (std::size_t i = 0; i < num_buses; ++i)
      {
        buses_[i]->evaluateJacobian();
      }

      // Stamped components keep the Jacobians in the snapshot
      const std::vector<ComponentT*>* components = &components_;
      if (jacobianSnapshotCurrent())
      {
        components = &evaluated_components_;
      }

      const auto num_components = components->size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (std::size_t i = 0; i < num_components; ++i)
      {
        (*components)[i]->evaluateJacobian();
      }

      const auto num_subsystems = subsystems_.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if (num_subsystems > 1)
#endif
      for (std::size_t i = 0; i < num_subsystems; ++i)
      {
        subsystems_[i]->copyExternalBuses();
        subsystems_[i]->evaluateCooJacobians();
      }
    }

    /**
     * @brief True if the constant Jacobian values are still valid
     */
    template <typename scalar_type, typename index_type>
    bool SystemModel<scalar_type, index_type>::jacobianSnapshotCurrent()
    {
      return ensureNetworkCurrent()
             && csr_jac_ != nullptr
             && jacobian_snapshot_ready_
             && jacobian_snapshot_epoch_ == network_epoch_;
    }

    /**
     * @brief Sum stamped components once and record where varying entries go.
     *
     * @pre All COO Jacobians are current. Components and buses are visited in
     * the order that map_to_csr_ was built.
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::snapshotConstantJacobian()
    {
      constant_jacobian_values_.assign(static_cast<size_t>(nnz_), RealT{0});
      varying_jacobian_to_csr_.clear();
      varying_jacobian_sources_.clear();

      IdxT counter = 0;
      auto next    = evaluated_components_.begin();
      for (auto* component : components_)
      {
        const bool varies = next != evaluated_components_.end() && *next == component;
        if (varies)
        {
          ++next;
        }

        auto* jacobian = component->getCooJacobian();
        if (jacobian == nullptr)
        {
          continue;
        }

        const RealT* values = jacobian->getValues();
        for (IdxT i = 0; i < jacobian->getNnz(); ++i, ++counter)
        {
          if (varies)
          {
            varying_jacobian_to_csr_.push_back(map_to_csr_[counter]);
            varying_jacobian_sources_.push_back(values + i);
          }
          else
          {
            constant_jacobian_values_[static_cast<size_t>(map_to_csr_[counter])] += values[i];
          }
        }
      }

      for (auto* bus : buses_)
      {
        auto* jacobian = bus->getCooJacobian();
        if (jacobian == nullptr)
        {
          continue;
        }

        const RealT* values = jacobian->getValues();
        for (IdxT i = 0; i < jacobian->getNnz(); ++i, ++counter)
        {
          varying_jacobian_to_csr_.push_back(map_to_csr_[counter]);
          varying_jacobian_sources_.push_back(values + i);
        }
      }

      jacobian_snapshot_epoch_ = network_epoch_;
      jacobian_snapshot_ready_ = true;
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
      const bool snapshot_current = jacobianSnapshotCurrent();

      evaluateCooJacobians();

      if (snapshot_current)
      {
        RealT* vals = csr_jac_->getValues();
        std::copy(constant_jacobian_values_.begin(), constant_jacobian_values_.end(), vals);
        for (size_t i = 0; i < varying_jacobian_to_csr_.size(); ++i)
        {
          vals[varying_jacobian_to_csr_[i]] += *varying_jacobian_sources_[i];
        }
        return 0;
      }

      // Build or update system CSR Jacobian. All passes must visit systems in
      // the same order.
      if (csr_jac_ == nullptr)
      {
        // Count the number of non-zeros
        IdxT nnz_dup = 0;

        std::vector<SystemModel*> systems{this};
        for (size_t k = 0; k < systems.size(); ++k)
        {
          SystemModel* system = systems[k];
          systems.insert(systems.end(), system->subsystems_.begin(), system->subsystems_.end());

          for (const auto& component : system->components_)
          {
            const auto component_jacobian = component->getCooJacobian();

            if (component_jacobian != nullptr)
            {
              nnz_dup += component_jacobian->getNnz();
            }
            else
            {
              Log::warning() << "A component has returned a nullptr Jacobian.\n";
            }
          }

          for (const auto& bus : system->buses_)
          {
            auto bus_jacobian = bus->getCooJacobian();

            if (bus_jacobian != nullptr)
            {
              nnz_dup += bus_jacobian->getNnz();
            }
            else
            {
              Log::warning() << "A bus has returned a nullptr Jacobian.\n";
            }
          }
        }

        // Allocate COO triplet arrays (we own these until we hand off to CsrMatrix)
        IdxT*  rows_dup = new IdxT[static_cast<size_t>(nnz_dup)];
        IdxT*  cols_dup = new IdxT[static_cast<size_t>(nnz_dup)];
        RealT* vals_dup = new RealT[static_cast<size_t>(nnz_dup)];

        IdxT counter = 0;

        systems = {this};
        for (size_t k = 0; k < systems.size(); ++k)
        {
          SystemModel* system = systems[k];
          systems.insert(systems.end(), system->subsystems_.begin(), system->subsystems_.end());

          for (const auto& component : system->components_)
          {
            auto component_jacobian = component->getCooJacobian();

            if (component_jacobian != nullptr)
            {
              const IdxT*  rows    = component_jacobian->getRowData();
              const IdxT*  columns = component_jacobian->getColData();
              const RealT* values  = component_jacobian->getValues();
              for (IdxT i = 0; i < component_jacobian->getNnz(); ++i)
              {
                rows_dup[counter] = rows[i];
                cols_dup[counter] = columns[i];
                vals_dup[counter] = values[i];
                counter++;
              }
            }
            else
            {
              Log::warning() << "A component has returned a nullptr Jacobian.\n";
            }
          }

          for (const auto& bus : system->buses_)
          {
            auto bus_jacobian = bus->getCooJacobian();

            if (bus_jacobian != nullptr)
            {
              const IdxT*  rows    = bus_jacobian->getRowData();
              const IdxT*  columns = bus_jacobian->getColData();
              const RealT* values  = bus_jacobian->getValues();
              for (IdxT i = 0; i < bus_jacobian->getNnz(); ++i)
              {
                rows_dup[counter] = rows[i];
                cols_dup[counter] = columns[i];
                vals_dup[counter] = values[i];
                counter++;
              }
            }
            else
            {
              Log::warning() << "A bus has returned a nullptr Jacobian.\n";
            }
          }
        }

        // Build the system COO Jacobian
        const IdxT n = offset_ + size_;
        CooMatrixT jac(n, n, nnz_dup, &rows_dup, &cols_dup, &vals_dup);

        // Populate CSR data with sort and deduplicate
        IdxT* row_ptrs = jac.getCsrRowData();

        // Deduplicated nnz
        nnz_ = jac.getNnz();

        // Allocate cols/vals with deduplicated nnz
        IdxT*  cols = new IdxT[static_cast<size_t>(nnz_)];
        RealT* vals = new RealT[static_cast<size_t>(nnz_)];

        std::copy(jac.getColData(), jac.getColData() + nnz_, cols);
        std::copy(jac.getValues(), jac.getValues() + nnz_, vals);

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
      else
      {
        // Zero out values
        RealT* vals = csr_jac_->getValues();
        for (IdxT i = 0; i < csr_jac_->getNnz(); ++i)
        {
          vals[i] = 0.0;
        }

        // Update CSR values from component and bus Jacobians
        IdxT counter = 0;

        std::vector<SystemModel*> systems{this};
        for (size_t k = 0; k < systems.size(); ++k)
        {
          SystemModel* system = systems[k];
          systems.insert(systems.end(), system->subsystems_.begin(), system->subsystems_.end());

          for (const auto& component : system->components_)
          {
            auto component_jacobian = component->getCooJacobian();

            if (component_jacobian != nullptr)
            {
              const RealT* values = component_jacobian->getValues();
              for (IdxT i = 0; i < component_jacobian->getNnz(); ++i)
              {
                vals[map_to_csr_[counter]] += values[i];
                counter++;
              }
            }
          }

          for (const auto& bus : system->buses_)
          {
            auto bus_jacobian = bus->getCooJacobian();

            if (bus_jacobian != nullptr)
            {
              const RealT* values = bus_jacobian->getValues();
              for (IdxT i = 0; i < bus_jacobian->getNnz(); ++i)
              {
                vals[map_to_csr_[counter]] += values[i];
                counter++;
              }
            }
          }
        }
      }

      if (network_usable_)
      {
        snapshotConstantJacobian();
      }

      // Log::misc() << "System Enzyme Jacobian\n";
      // csr_jac_->print(Log::misc());

      return 0;
    }

    // Available template instantiations
    // template class SystemModel<double, long int>;
    template class SystemModel<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
