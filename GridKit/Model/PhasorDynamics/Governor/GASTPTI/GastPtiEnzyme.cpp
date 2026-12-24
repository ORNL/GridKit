/**
 * @file GastPtiEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the GASTPTI governor model.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GastPtiImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /**
       * @brief Assemble the sparse GASTPTI Jacobian with Enzyme.
       *
       * Differentiates the internal residual with respect to state, derivative,
       * and linked signal variables, then constructs the model COO matrix.
       *
       * @pre allocate() has sized the model and Jacobian index maps.
       * @pre setIndices() and evaluateResidual() have run at the current state.
       * @pre The containing solver has set the current integration coefficient
       *      and global variable/residual indices.
       */
      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::evaluateJacobian()
      {
        using ModelT = GastPti<ScalarT, IdxT>;
        using Fn     = GridKit::Enzyme::Sparse::MemberFunctions;

        const auto size   = static_cast<size_t>(size_);
        const auto w_size = static_cast<size_t>(w_size_);
        const auto h_size = static_cast<size_t>(h_size_);

        if (J_rows_buffer_ == nullptr)
        {
          const auto buffer_size = 2 * size * size + size * w_size + h_size * (size + w_size);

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
        const auto* h_indices = h_indices_.getData();

        nnz_ = 0;

        GridKit::Enzyme::Sparse::DfDy<ModelT, Fn::InternalResidual>::eval(
            this,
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

        GridKit::Enzyme::Sparse::DfDyp<ModelT, Fn::InternalResidual>::eval(
            this,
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

        GridKit::Enzyme::Sparse::DfDw<ModelT, Fn::InternalResidual>::eval(
            this,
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

        GridKit::Enzyme::Sparse::DhDy<ModelT, Fn::CouplingResidual>::eval(
            this,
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

        GridKit::Enzyme::Sparse::DhDw<ModelT, Fn::CouplingResidual>::eval(
            this,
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

        return this->constructCoo();
      }

      template class GastPti<double, long int>;
      template class GastPti<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::GastPti, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
