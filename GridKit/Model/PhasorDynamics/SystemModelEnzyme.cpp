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
     */
    template <typename scalar_type, typename index_type>
    void SystemModel<scalar_type, index_type>::evaluateCooJacobians()
    {
      // Initialize bus Jacobians
      for (const auto& bus : evaluatedBuses())
      {
        bus->evaluateJacobian();
      }

      // Evaluate component Jacobians, including contribution to the bus Jacobians
      for (const auto& component : evaluatedComponents())
      {
        component->evaluateJacobian();
      }

      for (const auto& subsystem : subsystems_)
      {
        subsystem->evaluateCooJacobians();
      }
    }

    /**
     * @brief Evaluate system Jacobian using component-level Jacobians.
     *
     * - Evaluate component-level Jacobians (stored as CooMatrixT), including subsystems'.
     * - If not already constructed, construct system-level Jacobian.
     *   This used a system-level CooMatrix to deduplicate and sort the sparsity pattern.
     * - On reuse, add varying blocks to the cached linear contributions where available.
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
      evaluateCooJacobians();

      // Build or update system CSR Jacobian. All passes must visit systems in
      // the same order.
      const bool first      = csr_jac_ == nullptr;
      IdxT       linear_nnz = 0;
      if (first)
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
              const auto count  = component_jacobian->getNnz();
              nnz_dup          += count;
              if (component->hasLinearResidual())
              {
                linear_nnz += count;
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

      // F = J*y requires all terminal voltages to be local state variables.
      if (!*cache_valid_ && !is_subsystem_ && subsystems_.empty() && external_buses_.empty()
          && std::all_of(buses_.begin(), buses_.end(), [](auto* bus)
                         { return bus->BusType() == BusT::BusTypeT::DEFAULT && bus->size() == 2; }))
      {
        linear_jacobian_.assign(nnz_, RealT{0});
        linear_entries_.clear();
        if (first)
        {
          linear_entries_.reserve(linear_nnz);
        }
        active_buses_.clear();
        nonlinear_components_.clear();
        varying_jacobians_.clear();

        // Follow the original COO order, including structural zeros.
        IdxT       offset     = 0;
        const auto addVarying = [&](CooMatrixT* jac)
        {
          if (jac != nullptr)
          {
            varying_jacobians_.emplace_back(jac, offset);
            offset += jac->getNnz();
          }
        };
        for (auto* component : components_)
        {
          auto* jac = component->getCooJacobian();
          if (jac == nullptr || !component->hasLinearResidual())
          {
            nonlinear_components_.push_back(component);
            addVarying(jac);
            continue;
          }

          const auto* rows   = jac->getRowData();
          const auto* cols   = jac->getColData();
          const auto* values = jac->getValues();
          const IdxT  count  = jac->getNnz();
          for (IdxT i = 0; i < count; ++i)
          {
            linear_jacobian_[map_to_csr_[offset++]] += values[i];
            if (values[i] != ZERO<RealT>)
            {
              linear_entries_.push_back({rows[i], cols[i], values[i]});
            }
          }
        }
        for (auto* bus : buses_)
        {
          auto* jac = bus->getCooJacobian();
          if (auto* pq = dynamic_cast<Bus<ScalarT, IdxT>*>(bus))
          {
            pq->bindLinearCache(cache_valid_);
            if (!pq->hasFaults() && jac != nullptr)
            {
              // A PQ bus with no scheduled faults contributes zero but retains its COO slots.
              offset += jac->getNnz();
              continue;
            }
          }
          active_buses_.push_back(bus);
          addVarying(jac);
        }
        *cache_valid_ = true;
      }

      if (first)
      {
        return 0;
      }

      if (*cache_valid_)
      {
        auto* vals = csr_jac_->getValues();
        std::copy(linear_jacobian_.begin(), linear_jacobian_.end(), vals);
        for (const auto& [jac, offset] : varying_jacobians_)
        {
          const auto* values = jac->getValues();
          const IdxT  count  = jac->getNnz();
          for (IdxT i = 0; i < count; ++i)
          {
            vals[map_to_csr_[offset + i]] += values[i];
          }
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

      // Log::misc() << "System Enzyme Jacobian\n";
      // csr_jac_->print(Log::misc());

      return 0;
    }

    // Available template instantiations
    // template class SystemModel<double, long int>;
    template class SystemModel<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
