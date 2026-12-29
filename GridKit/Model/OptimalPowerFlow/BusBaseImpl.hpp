/**
 * @file BusBaseImpl.hpp
 * @brief Definition of the optimal power flow bus base.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <new>
#include <numeric>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/BusBase.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    using Log = ::GridKit::Utilities::Logger;

    template <typename scalar_type, typename index_type>
    template <BusKernels<scalar_type, index_type> bus_type>
    BusBase<scalar_type, index_type>::BusBase(
        std::type_identity<bus_type>,
        std::string id)
      : id_(std::move(id)),
        size_{Utilities::enum_size<typename bus_type::InternalVariablesT>(),
              Utilities::enum_size<typename bus_type::InternalConstraintsT>()},
        shared_size_{bus_type::NUM_SHARED_VARIABLES, bus_type::NUM_SHARED_CONSTRAINTS}
    {
      tag_.assign(size_.constraints, false);
      if (variable_indices_.resize(size_.variables) != 0
          || constraint_indices_.resize(size_.constraints) != 0
          || jacobian_entries_.resize(size_.constraints * size_.variables) != 0
          || hessian_entries_.resize(size_.variables * size_.variables) != 0)
      {
        Log::error() << id_ << ": failed to allocate the derivative buffers\n";
        throw std::bad_alloc{};
      }
    }

    template <typename scalar_type, typename index_type>
    int BusBase<scalar_type, index_type>::fixVariable(IdxT index, RealT value)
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
    int BusBase<scalar_type, index_type>::bind(VectorT&     x,
                                               RealVectorT& x_lower,
                                               RealVectorT& x_upper,
                                               RealVectorT& gradient,
                                               VectorT&     g,
                                               RealVectorT& g_lower,
                                               RealVectorT& g_upper,
                                               RealVectorT& lambda,
                                               BlockT       offset)
    {
      const auto [column, row] = offset;
      const auto [n, m]        = size_;
      const IdxT variables     = std::min({x.getSize(), x_lower.getSize(), x_upper.getSize(), gradient.getSize()});
      const IdxT constraints   = std::min({g.getSize(), g_lower.getSize(), g_upper.getSize(), lambda.getSize()});
      if (column > variables || n > variables - column
          || row > constraints || m > constraints - row)
      {
        Log::error() << id_ << ": system vectors are too small for the bus blocks\n";
        return 1;
      }

      auto* x_data        = x.getData();
      auto* x_lower_data  = x_lower.getData();
      auto* x_upper_data  = x_upper.getData();
      auto* gradient_data = gradient.getData();
      auto* g_data        = g.getData();
      auto* g_lower_data  = g_lower.getData();
      auto* g_upper_data  = g_upper.getData();
      auto* lambda_data   = lambda.getData();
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

      offset_       = offset;
      IdxT* columns = variable_indices_.getData();
      IdxT* rows    = constraint_indices_.getData();
      std::iota(columns, columns + n, column);
      std::iota(rows, rows + m, row);
      variable_indices_.setDataUpdated();
      constraint_indices_.setDataUpdated();
      return 0;
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
