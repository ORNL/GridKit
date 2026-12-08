#include "AssembleJacobian.hpp"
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
      for (const auto& bus : buses_)
      {
        bus->evaluateJacobian();
      }

      // Evaluate component Jacobians, including contribution to the bus Jacobians
      for (const auto& component : components_)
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
      evaluateCooJacobians();

      auto visit = [&](auto&& add)
      {
        std::vector<SystemModel*> systems{this};
        for (size_t k = 0; k < systems.size(); ++k)
        {
          auto* system = systems[k];
          systems.insert(systems.end(), system->subsystems_.begin(), system->subsystems_.end());
          auto collect = [&](auto& components)
          {
            for (auto* component : components)
            {
              if (auto* jac = component->getCooJacobian())
                add(jac->getNnz(), jac->getRowData(), jac->getColData(), jac->getValues());
            }
          };
          collect(system->components_);
          collect(system->buses_);
        }
      };
      assembleJacobian(offset_ + size_, visit, csr_jac_, &map_to_csr_);
      nnz_ = csr_jac_->getNnz();
      return 0;
    }

    // Available template instantiations
    // template class SystemModel<double, long int>;
    template class SystemModel<double, size_t>;
    template class ComponentRegistry<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
