/**
 * @file ComponentImpl.hpp
 * @brief Definition of `Component`, included by model translation units.
 *
 * A component evaluates on a local copy. `gather` copies its own variables,
 * the variables at each port and the signal inputs into one fixed-size array,
 * the model evaluates there, and the scatter functions add the results back
 * into the system vectors.
 *
 * Gathers only read, so they are safe in parallel. Scatters are not: every
 * device at a bus adds to that bus's entries, so those additions must be
 * synchronized, and buses with many devices are the likely bottleneck.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <new>
#include <numeric>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type>
    template <ComponentKernels<scalar_type, index_type> ModelT>
    Component<scalar_type, index_type>::Component(std::type_identity<ModelT>, std::string id)
      : id_(std::move(id)),
        size_(internalSize<ModelT>()),
        signal_inputs_(Utilities::enum_size<typename ModelT::SignalInputPortsT>())
    {
      tag_.assign(size_.constraints, false);
      for (IdxT port = 0; port < ModelT::NUM_PORT_VARIABLES.size(); ++port)
      {
        ports_.push_back({{ModelT::NUM_PORT_VARIABLES[port], ModelT::NUM_PORT_CONSTRAINTS[port]}});
      }

      constexpr Block local = localSize<ModelT>();
      if (local_x_.resize(local.variables) != 0
          || local_g_.resize(local.constraints) != 0
          || variable_indices_.resize(local.variables) != 0
          || constraint_indices_.resize(local.constraints) != 0
          || jacobian_entries_.resize(local.constraints * local.variables) != 0
          || hessian_entries_.resize(local.variables * local.variables) != 0)
      {
        Log::error() << id_ << ": failed to allocate the local buffers\n";
        throw std::bad_alloc{};
      }
      const std::span columns(variable_indices_.getData(), local.variables);
      signal_indices_ = columns.last(signal_inputs_.size());
    }

    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::connect(IdxT port, Component& component, const Block& offset)
    {
      if (system_ || port >= ports_.size())
      {
        return 1;
      }

      const Block& size      = ports_[port].size;
      const Block& available = component.size_;
      if (offset.variables > available.variables
          || size.variables > available.variables - offset.variables
          || offset.constraints > available.constraints
          || size.constraints > available.constraints - offset.constraints)
      {
        return 1;
      }

      ports_[port].component = &component;
      ports_[port].offset    = offset;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::fixVariable(IdxT index, RealT value)
    {
      if (index >= x_lower_.getSize())
      {
        Log::error() << id_ << ": invalid variable index " << index << '\n';
        return 1;
      }

      auto& lower = x_lower_.getData()[index];
      auto& upper = x_upper_.getData()[index];
      if (!std::isfinite(value) || value < lower || value > upper)
      {
        Log::error() << id_ << ": cannot fix variable " << index << " at "
                     << value << " within [" << lower << ", " << upper << "]\n";
        return 1;
      }

      lower = upper = value;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::evaluateObjective()
    {
      ScalarT* x = local_x_.getData();
      gather(x);
      f_ = objective(x, x + size_.variables);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::evaluateConstraints()
    {
      ScalarT* x = local_x_.getData();
      ScalarT* g = local_g_.getData();
      gather(x);
      local_g_.setToZero();
      internalConstraints(x, x + size_.variables, g);
      externalConstraints(x, x + size_.variables, g + size_.constraints);
      scatterConstraints(g);
      return 0;
    }

    /// Copy each local variable from the system into `x`
    template <typename scalar_type, typename index_type>
    void Component<scalar_type, index_type>::gather(ScalarT* x) const
    {
      const ScalarT* variables = system_->x_.getData();
      const IdxT*    columns   = variable_indices_.getData();
      for (IdxT j = 0; j < variable_indices_.getSize(); ++j)
      {
        x[j] = variables[columns[j]];
      }
    }

    /// Copy the multiplier of each local constraint from the system into `lambda`
    template <typename scalar_type, typename index_type>
    void Component<scalar_type, index_type>::gatherMultipliers(RealT* lambda) const
    {
      const RealT* multipliers = system_->lambda_.getData();
      const IdxT*  rows        = constraint_indices_.getData();
      for (IdxT i = 0; i < constraint_indices_.getSize(); ++i)
      {
        lambda[i] = multipliers[rows[i]];
      }
    }

    /// Global column of each local variable and row of each local constraint contribution
    template <typename scalar_type, typename index_type>
    void Component<scalar_type, index_type>::setIndices()
    {
      IdxT* columns = variable_indices_.getData();
      IdxT* rows    = constraint_indices_.getData();
      std::iota(columns, columns + size_.variables, offset_.variables);
      std::iota(rows, rows + size_.constraints, offset_.constraints);
      columns += size_.variables;
      rows    += size_.constraints;
      for (const Port& port : ports_)
      {
        std::iota(columns, columns + port.size.variables, port.component->offset_.variables + port.offset.variables);
        std::iota(rows, rows + port.size.constraints, port.component->offset_.constraints + port.offset.constraints);
        columns += port.size.variables;
        rows    += port.size.constraints;
      }
    }

    /// Connected inputs share their source's column. Each open input has its own.
    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::setSignalIndices(IdxT& next_open)
    {
      for (IdxT i = 0; i < signal_inputs_.size(); ++i)
      {
        const auto& inlet = *signal_inputs_[i];
        if (!inlet.connected())
        {
          signal_indices_[i] = next_open++;
          continue;
        }
        if (!inlet.linked())
        {
          Log::error() << id_ << ": signal input has no linked source\n";
          return 1;
        }
        const IdxT column = inlet.signalVariableIndex();
        if (column >= system_->x_.getSize()
            || &inlet.readSignal() != system_->x_.getData() + column)
        {
          Log::error() << id_ << ": signal source must belong to this system\n";
          return 1;
        }
        signal_indices_[i] = column;
      }
      return 0;
    }

    /// Add the local gradient to the system gradient
    template <typename scalar_type, typename index_type>
    void Component<scalar_type, index_type>::scatterGradient(const RealT* gradient)
    {
      RealT*      target  = system_->gradient_.getData();
      const IdxT* columns = variable_indices_.getData();
      for (IdxT j = 0; j < variable_indices_.getSize(); ++j)
      {
        target[columns[j]] += gradient[j];
      }
    }

    /// Add the local contributions to the system constraints
    template <typename scalar_type, typename index_type>
    void Component<scalar_type, index_type>::scatterConstraints(const ScalarT* g)
    {
      ScalarT*    target = system_->g_.getData();
      const IdxT* rows   = constraint_indices_.getData();
      for (IdxT i = 0; i < constraint_indices_.getSize(); ++i)
      {
        target[rows[i]] += g[i];
      }
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
