/**
 * @file ComponentImpl.hpp
 * @brief Definition of `Component`, included by model translation units.
 *
 * A component evaluates on a local copy. `gather` copies its own variables,
 * the voltage at each bus, then each signal input into one fixed-size array,
 * the model evaluates there, and the scatter functions add the results back
 * into the system vectors.
 *
 * Gathers only read, so they are safe in parallel. Scatters are not: every
 * device at a bus adds to that bus's entries, so those additions must be
 * synchronized, and buses with many devices are the likely bottleneck.
 */

#pragma once

#include <new>
#include <numeric>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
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
        bus_ports_(Utilities::enum_size<typename ModelT::BusesT>(), nullptr),
        signal_inputs_(Utilities::enum_size<typename ModelT::SignalInputsT>())
    {
      tag_.assign(size_.constraints, false);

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
    }

    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::connect(IdxT port, const BusT& bus)
    {
      if (system_ || port >= bus_ports_.size())
      {
        return 1;
      }

      bus_ports_[port] = &bus;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::connect(IdxT input, const SignalT& signal)
    {
      if (system_ || input >= signal_inputs_.size() || signal.size() != 1)
      {
        return 1;
      }

      signal_inputs_[input] = signal;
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
      for (const BusT* bus : bus_ports_)
      {
        std::iota(columns, columns + NUM_BUS_VARIABLES, bus->voltage().variableIndex());
        std::iota(rows, rows + NUM_BUS_CONSTRAINTS, bus->balance());
        columns += NUM_BUS_VARIABLES;
        rows    += NUM_BUS_CONSTRAINTS;
      }
      for (const auto& signal : signal_inputs_)
      {
        *columns++ = signal->variableIndex();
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
