#pragma once

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>

namespace GridKit::PhasorDynamics
{
  /// Assemble the sparse derivatives of f(y, yp, w) and, when present, h(y, w).
  template <typename scalar_type, typename index_type>
  template <typename ModelT>
  int Component<scalar_type, index_type>::evaluateSparseJacobian(ModelT& model)
  {
    using Fn = GridKit::Enzyme::Sparse::MemberFunctions;

    const auto size   = static_cast<size_t>(size_);
    const auto w_size = static_cast<size_t>(w_size_);
    const auto h_size = static_cast<size_t>(h_size_);

    if (J_rows_buffer_ == nullptr)
    {
      const auto buffer_size = 2 * size * size + size * w_size + h_size * (size + w_size)
                               + published_currents_.size();

      J_rows_buffer_ = new IdxT[buffer_size];
      J_cols_buffer_ = new IdxT[buffer_size];
      J_vals_buffer_ = new RealT[buffer_size];
    }

    gather();

    const auto* y  = y_.getData();
    const auto* yp = yp_.getData();
    const auto* w  = w_.getData();

    const auto* y_indices = y_indices_.getData();
    const auto* w_indices = w_indices_.getData();
    const auto* f_indices = f_indices_.getData();

    if (!in_service_)
    {
      for (size_t i = 0; i < size; ++i)
      {
        J_rows_buffer_[i] = f_indices[i];
        J_cols_buffer_[i] = y_indices[i];
        J_vals_buffer_[i] = -ONE<RealT>;
      }
      nnz_ = size_;
      return constructCoo();
    }

    nnz_ = 0;

    for (const auto& [row, col] : published_currents_)
    {
      J_rows_buffer_[nnz_] = row;
      J_cols_buffer_[nnz_] = col;
      J_vals_buffer_[nnz_] = ONE<RealT>;
      ++nnz_;
    }

    GridKit::Enzyme::Sparse::DfDy<ModelT, Fn::InternalResidual>::eval(
        &model,
        size,
        size,
        f_indices,
        y_indices,
        y,
        yp,
        w,
        J_rows_buffer_,
        J_cols_buffer_,
        J_vals_buffer_,
        nnz_);

    if constexpr (requires { model.evaluateInternalResidual(y, yp, w, f_.getData()); })
    {
      GridKit::Enzyme::Sparse::DfDyp<ModelT, Fn::InternalResidual>::eval(
          &model,
          size,
          size,
          f_indices,
          y_indices,
          y,
          yp,
          w,
          alpha_,
          J_rows_buffer_,
          J_cols_buffer_,
          J_vals_buffer_,
          nnz_);
    }

    GridKit::Enzyme::Sparse::DfDw<ModelT, Fn::InternalResidual>::eval(
        &model,
        size,
        w_size,
        f_indices,
        w_indices,
        y,
        yp,
        w,
        J_rows_buffer_,
        J_cols_buffer_,
        J_vals_buffer_,
        nnz_);

    constexpr bool READS_INPUTS = requires { model.evaluateCouplingResidual(y, yp, w, h_.getData()); };

    if constexpr (READS_INPUTS || requires { model.evaluateCouplingResidual(y, h_.getData()); })
    {
      const auto* h_indices = h_indices_.getData();
      GridKit::Enzyme::Sparse::DhDy<ModelT, Fn::CouplingResidual>::eval(
          &model,
          h_size,
          size,
          h_indices,
          y_indices,
          y,
          yp,
          w,
          J_rows_buffer_,
          J_cols_buffer_,
          J_vals_buffer_,
          nnz_);
    }

    if constexpr (READS_INPUTS)
    {
      const auto* h_indices = h_indices_.getData();
      GridKit::Enzyme::Sparse::DhDw<ModelT, Fn::CouplingResidual>::eval(
          &model,
          h_size,
          w_size,
          h_indices,
          w_indices,
          y,
          yp,
          w,
          J_rows_buffer_,
          J_cols_buffer_,
          J_vals_buffer_,
          nnz_);
    }
    return constructCoo();
  }
} // namespace GridKit::PhasorDynamics
