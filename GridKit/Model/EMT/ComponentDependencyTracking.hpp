/**
 * @file ComponentDependencyTracking.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Partials of EMT models whose parameters size their layouts.
 *
 * The value and derivative of local value j are tracked as 2j and 2j + 1, at
 * their current values. Dependencies scaled by zero are kept, so the pattern
 * does not change. A signal input has no derivative, and a system input is not
 * a variable, so it has no entries.
 *
 * A model forwards `allocate`, which allocates its entries and stores its
 * partials. A model that is not linear also forwards `evaluateJacobian`,
 * which stores them again at every Jacobian evaluation, without allocating
 * the entries again.
 */

#pragma once

#include <algorithm>
#include <new>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Allocate the derivative entries of `model` and store its
     *        partials at the current values.
     *
     * @tparam ModelT Model providing the kernels.
     * @param[in] model This component as its derived type.
     * @return 0.
     *
     * @throws std::bad_alloc if the entries cannot be allocated.
     *
     * @pre The system has bound this component.
     */
    template <typename scalar_type, typename index_type>
    template <typename ModelT>
    int Component<scalar_type, index_type>::allocate(const ModelT& model)
    {
      return evaluatePartials(model);
    }

    /**
     * @brief Store the entries and the partials dF/dy and dF/dy' of `model` at
     *        the current values.
     *
     * @tparam ModelT Model providing the kernels.
     * @param[in] model This component as its derived type.
     * @return 0.
     *
     * @throws std::bad_alloc if the entries cannot be allocated.
     *
     * @pre The system has bound this component.
     */
    template <typename scalar_type, typename index_type>
    template <typename ModelT>
    int Component<scalar_type, index_type>::evaluatePartials(const ModelT& model)
    {
      using Variable = DependencyTracking::Variable;

      const IdxT num_values      = variable_indices_.size();
      const IdxT num_derivatives = size_ + buses_size_;
      const IdxT num_residuals   = residual_indices_.size();

      // A model that is not linear tracks at every Jacobian evaluation, so the components of a model share these
      static thread_local std::vector<Variable> y;
      static thread_local std::vector<Variable> yp;
      static thread_local std::vector<Variable> f;

      const bool numbered = y.size() == num_values && yp.size() == num_derivatives;
      if (!numbered)
      {
        y.assign(num_values, Variable{});
        yp.assign(num_derivatives, Variable{});
        for (IdxT value = 0; value < num_values; ++value)
        {
          y[value].setVariableNumber(2 * value);
        }
        for (IdxT value = 0; value < num_derivatives; ++value)
        {
          yp[value].setVariableNumber(2 * value + 1);
        }
      }
      f.assign(num_residuals, Variable{});

      const auto [w, wp] = gather();
      for (IdxT value = 0; value < size_; ++value)
      {
        y[value].setValue(static_cast<double>(y_.getData()[value]));
        yp[value].setValue(static_cast<double>(yp_.getData()[value]));
      }
      for (IdxT value = size_; value < num_values; ++value)
      {
        y[value].setValue(static_cast<double>(w[value - size_]));
      }
      for (IdxT value = size_; value < num_derivatives; ++value)
      {
        yp[value].setValue(static_cast<double>(wp[value - size_]));
      }
      evaluateKernels(model, y.data(), yp.data(), y.data() + size_, yp.data() + size_, f.data());

      // The value and derivative of a local variable are adjacent in the dependency map
      const auto partials = [this, num_residuals](auto entry)
      {
        for (IdxT row = 0; row < num_residuals; ++row)
        {
          IdxT  last  = INVALID_INDEX<IdxT>;
          RealT dfdy  = ZERO<RealT>;
          RealT dfdyp = ZERO<RealT>;

          const auto store = [&]
          {
            if (last != INVALID_INDEX<IdxT> && variable_indices_[last] != INVALID_INDEX<IdxT>)
            {
              entry(row, last, dfdy, dfdyp);
            }
            dfdy  = ZERO<RealT>;
            dfdyp = ZERO<RealT>;
          };
          for (const auto& [number, value] : f[row].getDependencies())
          {
            const auto local = static_cast<IdxT>(number / 2);
            if (local != last)
            {
              store();
              last = local;
            }

            if (number % 2 == 0)
            {
              dfdy = static_cast<RealT>(value);
            }
            else
            {
              dfdyp = static_cast<RealT>(value);
            }
          }
          store();
        }
      };

      // The pattern does not change, so the entries are allocated once
      IdxT nnz = 0;
      partials([&nnz](IdxT, IdxT, RealT, RealT)
               { ++nnz; });
      if (jacobian_entries_.rows.getSize() != nnz || dfdy_.getSize() != nnz || dfdyp_.getSize() != nnz)
      {
        if (jacobian_entries_.resize(nnz) != 0 || dfdy_.resize(nnz) != 0 || dfdyp_.resize(nnz) != 0)
        {
          Log::error() << id_ << ": failed to allocate the derivative entries\n";
          throw std::bad_alloc{};
        }
      }

      IdxT*  rows  = jacobian_entries_.rows.getData();
      IdxT*  cols  = jacobian_entries_.cols.getData();
      RealT* dfdy  = dfdy_.getData();
      RealT* dfdyp = dfdyp_.getData();
      IdxT   entry = 0;
      partials([&](IdxT row, IdxT local, RealT value, RealT derivative)
               {
                 rows[entry]  = residual_indices_[row];
                 cols[entry]  = variable_indices_[local];
                 dfdy[entry]  = value;
                 dfdyp[entry] = derivative;
                 ++entry; });
      jacobian_entries_.nnz = nnz;
      return 0;
    }

    /**
     * @brief Store the partials of `model` at the current values, then set
     *        the Jacobian entries to dF/dy + alpha dF/dy'.
     *
     * A model that is not linear forwards `evaluateJacobian` here.
     *
     * @tparam ModelT Model providing the kernels.
     * @param[in] model This component as its derived type.
     * @return 0 on success, or the status of `evaluatePartials`.
     *
     * @pre The system has bound this component.
     */
    template <typename scalar_type, typename index_type>
    template <typename ModelT>
    int Component<scalar_type, index_type>::evaluateJacobian(const ModelT& model)
    {
      const int status = evaluatePartials(model);
      if (status != 0)
      {
        return status;
      }
      // The refill of this class, not the override that forwards here
      return Component::evaluateJacobian();
    }
  } // namespace EMT
} // namespace GridKit
