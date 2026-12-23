/**
 * @file SteadyState.hpp
 * @brief Steady state of a dynamic system as an optimal power flow component.
 */

#pragma once

#include <algorithm>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>

namespace GridKit
{
  namespace Model
  {
    /**
     * @brief Variables and equations of a dynamic system at rest
     *
     * The constraints are the residuals of the system at zero derivatives. The
     * variables are its state, then the unconnected inputs that its
     * initialization sets, in the order of the system. Other components of an
     * `OptimalPowerFlow::SystemModel` connect to them to add objectives and
     * constraints.
     *
     * @tparam system_type - Model with a Hessian and `inputVariables()`
     */
    template <typename system_type>
    class SteadyState final : public OptimalPowerFlow::Component<double, size_t>
    {
    public:
      using SystemT = system_type;

      /// Steady state of `system`, which is allocated with its inputs as variables
      explicit SteadyState(SystemT* system)
        : Component("SteadyState", {system->size() + system->inputVariables().size(), system->size()}),
          system_(system)
      {
      }

      ConfigurationChecks verify() const override
      {
        return ConfigurationChecks("SteadyState");
      }

      /// Start where the system initializes
      int initialize() override
      {
        if (system_->initialize() != 0)
        {
          return 1;
        }
        system_->yp().setToZero();

        RealT* x = std::copy_n(system_->y().getData(), system_->size(), x_.getData());
        for (const auto* input : system_->inputVariables())
        {
          *x++ = input->readSignal();
        }
        return 0;
      }

      int evaluateObjective() override
      {
        return 0;
      }

      int evaluateConstraints() override
      {
        if (evaluateResidual() != 0)
        {
          return 1;
        }

        const RealT* f = system_->getResidual().getData();
        for (IdxT i = 0; i < system_->size(); ++i)
        {
          g_.getData()[i] += f[i];
        }
        return 0;
      }

      int evaluateJacobian() override
      {
        // The residual reads the external variables that the derivatives use
        if (evaluateResidual() != 0 || system_->evaluateJacobian() != 0)
        {
          return 1;
        }

        auto*       jacobian = system_->getCsrJacobian();
        const IdxT* row_ptrs = jacobian->getRowData();
        const IdxT* cols     = jacobian->getColData();
        const auto* values   = jacobian->getValues();
        if (reserve(jacobian_entries_, jacobian->getNnz()) != 0)
        {
          return 1;
        }

        for (IdxT row = 0; row < system_->size(); ++row)
        {
          for (IdxT k = row_ptrs[row]; k < row_ptrs[row + 1]; ++k)
          {
            jacobian_entries_.rows.getData()[k]   = constraint_indices_.getData()[row];
            jacobian_entries_.cols.getData()[k]   = variable_indices_.getData()[cols[k]];
            jacobian_entries_.values.getData()[k] = values[k];
          }
        }
        return 0;
      }

      int evaluateHessian(RealT) override
      {
        if (evaluateResidual() != 0 || system_->evaluateHessian(lambda_.getData()) != 0)
        {
          return 1;
        }

        const auto& [rows, cols, values] = system_->hessianEntries();
        if (reserve(hessian_entries_, values.size()) != 0)
        {
          return 1;
        }

        for (IdxT k = 0; k < values.size(); ++k)
        {
          hessian_entries_.rows.getData()[k]   = variable_indices_.getData()[rows[k]];
          hessian_entries_.cols.getData()[k]   = variable_indices_.getData()[cols[k]];
          hessian_entries_.values.getData()[k] = values[k];
        }
        return 0;
      }

    private:
      /// Residual of the system at the variables
      int evaluateResidual()
      {
        const RealT* x = x_.getData();
        std::copy_n(x, system_->size(), system_->y().getData());
        system_->y().setDataUpdated();

        x += system_->size();
        for (auto* input : system_->inputVariables())
        {
          input->writeValue(*x++);
        }
        return system_->evaluateResidual();
      }

      /// Room for `nnz` entries
      static int reserve(CooBuffer& entries, IdxT nnz)
      {
        entries.nnz = nnz;
        if (entries.values.getSize() == nnz)
        {
          return 0;
        }
        return entries.resize(nnz);
      }

      SystemT* system_;
    };
  } // namespace Model
} // namespace GridKit
