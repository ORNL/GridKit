/**
 * @file ComponentImpl.hpp
 * @brief Definition of `Component`, included by model translation units.
 *
 * A component evaluates on a local copy. `gather` copies its internal and
 * external variables into one fixed-size array, the component evaluates there,
 * and the scatter functions add the results back into the system vectors.
 *
 * Gathers only read, so they are safe in parallel. Scatters are not: every
 * device at a bus adds to that bus's entries, so those additions must be
 * synchronized, and buses with many devices are the likely bottleneck.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>
#include <new>
#include <numeric>
#include <span>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    using Log = ::GridKit::Utilities::Logger;

    /// Size the local buffers, reserving the last external columns for signals.
    template <typename scalar_type, typename index_type>
    template <ComponentKernels<scalar_type, index_type> model_type>
    Component<scalar_type, index_type>::Component(
        std::type_identity<model_type>,
        std::string id)
      : size_(internalSize<model_type>()),
        id_(std::move(id)),
        signal_inputs_(Utilities::enum_size<typename model_type::SignalInputPortsT>())
    {
      using ModelT = model_type;

      tag_.assign(size_.constraints, false);

      constexpr BlockT local = localSize<model_type>();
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

      for (IdxT port = 0; port < ModelT::NUM_PORT_VARIABLES.size(); ++port)
      {
        ports_.push_back({{ModelT::NUM_PORT_VARIABLES[port],
                           ModelT::NUM_PORT_CONSTRAINTS[port]}});
      }

      const std::span columns(variable_indices_.getData(),
                              variable_indices_.getSize());
      signal_indices_ = columns.last(signal_inputs_.size());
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
      x_lower_.setDataUpdated();
      x_upper_.setDataUpdated();
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::bind(Component& system, BlockT offset)
    {
      const auto [column, row] = offset;
      const auto [n, m]        = size_;
      const IdxT variables     = std::min({system.x_.getSize(), system.x_lower_.getSize(), system.x_upper_.getSize(), system.gradient_.getSize()});
      const IdxT constraints   = std::min({system.g_.getSize(), system.g_lower_.getSize(), system.g_upper_.getSize(), system.lambda_.getSize()});
      if (column > variables || n > variables - column
          || row > constraints || m > constraints - row)
      {
        Log::error() << id_ << ": system vectors are too small for the component blocks\n";
        return 1;
      }

      auto* x_data        = system.x_.getData();
      auto* x_lower_data  = system.x_lower_.getData();
      auto* x_upper_data  = system.x_upper_.getData();
      auto* gradient_data = system.gradient_.getData();
      auto* g_data        = system.g_.getData();
      auto* g_lower_data  = system.g_lower_.getData();
      auto* g_upper_data  = system.g_upper_.getData();
      auto* lambda_data   = system.lambda_.getData();
      if ((variables && (!x_data || !x_lower_data || !x_upper_data || !gradient_data))
          || (constraints && (!g_data || !g_lower_data || !g_upper_data || !lambda_data)))
      {
        Log::error() << id_ << ": system vector data is null or stale\n";
        return 1;
      }

      if (x_.setData(x_data + column, n) != 0
          || x_lower_.setData(x_lower_data + column, n) != 0
          || x_upper_.setData(x_upper_data + column, n) != 0
          || gradient_.setData(gradient_data + column, n) != 0
          || g_.setData(g_data + row, m) != 0
          || g_lower_.setData(g_lower_data + row, m) != 0
          || g_upper_.setData(g_upper_data + row, m) != 0
          || lambda_.setData(lambda_data + row, m) != 0)
      {
        return 1;
      }

      offset_ = offset;
      system_ = &system;

      // Internal variables and constraints precede the port blocks.
      IdxT* columns = variable_indices_.getData();
      IdxT* rows    = constraint_indices_.getData();
      std::iota(columns, columns + n, column);
      std::iota(rows, rows + m, row);

      columns += n;
      rows    += m;
      for (const Port& port : ports_)
      {
        const BlockT& block       = port.bus->blockOffset();
        const IdxT    port_column = block.variables + port.offset.variables;
        const IdxT    port_row    = block.constraints + port.offset.constraints;
        std::iota(columns, columns + port.size.variables, port_column);
        std::iota(rows, rows + port.size.constraints, port_row);
        columns += port.size.variables;
        rows    += port.size.constraints;
      }
      variable_indices_.setDataUpdated();
      constraint_indices_.setDataUpdated();
      return 0;
    }

    /**
     * @brief Connect a port to the shared blocks of a bus before allocation.
     * @param[in] port Local port index.
     * @param[in] bus Bus that supplies variables and receives contributions.
     * @param[in] offset First variable and constraint relative to the bus.
     * @return 0 on success, 1 if the component is already bound, the port
     * is invalid, or its blocks do not fit within `bus.sharedBlockSize()`.
     * @post On failure the previous connection is unchanged.
     */
    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::connect(IdxT          port,
                                                    BusBaseT&     bus,
                                                    const BlockT& offset)
    {
      if (system_ || port >= ports_.size())
      {
        return 1;
      }

      const BlockT& size      = ports_[port].size;
      const BlockT& available = bus.sharedBlockSize();
      if (offset.variables > available.variables
          || size.variables > available.variables - offset.variables
          || offset.constraints > available.constraints
          || size.constraints > available.constraints - offset.constraints)
      {
        return 1;
      }

      ports_[port].bus    = &bus;
      ports_[port].offset = offset;
      return 0;
    }

    /// Each declared signal input must have an inlet, even if it is open.
    template <typename scalar_type, typename index_type>
    void Component<scalar_type, index_type>::checkSignalInputs(Model::ConfigurationChecks& checks) const
    {
      for (const auto* inlet : signal_inputs_)
      {
        checks.check(inlet != nullptr, std::format("{}: missing signal inlet", id_));
      }
    }

    /// Count the additional variables needed after verifying the inlets.
    template <typename scalar_type, typename index_type>
    index_type Component<scalar_type, index_type>::numOpenInputs() const
    {
      IdxT count = 0;
      for (const auto* inlet : signal_inputs_)
      {
        if (!inlet->connected())
        {
          ++count;
        }
      }
      return count;
    }

    /**
     * @brief Map connected inputs to their sources and give each open
     * input a separate column.
     * @param[in,out] next_open Next unused column for an open input.
     * @return 0 on success, 1 if a source is unlinked or outside the system.
     */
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
        const IdxT  column = inlet.signalVariableIndex();
        const auto& x      = system_->x_;
        if (column >= x.getSize()
            || &inlet.readSignal() != x.getData() + column)
        {
          Log::error() << id_
                       << ": signal source must belong to this system\n";
          return 1;
        }
        signal_indices_[i] = column;
      }
      variable_indices_.setDataUpdated();
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::evaluateObjective()
    {
      ScalarT* x = local_x_.getData();
      gather(x);
      local_x_.setDataUpdated();
      f_ = objective(x, x + size_.variables);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::evaluateConstraints()
    {
      ScalarT* x = local_x_.getData();
      ScalarT* g = local_g_.getData();
      gather(x);
      local_x_.setDataUpdated();
      local_g_.setToZero();
      internalConstraints(x, x + size_.variables, g);
      externalConstraints(x, x + size_.variables, g + size_.constraints);
      local_g_.setDataUpdated();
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

    /// Copy the system multipliers for the local constraints into `lambda`.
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
