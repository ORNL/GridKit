/**
 * @file HygovEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the HYGOV governor model.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "HygovImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::evaluateJacobian()
      {
        using namespace GridKit::Enzyme::Sparse;

        const auto size   = static_cast<size_t>(size_);
        const auto w_size = ws_indices_.size();

        if (J_rows_buffer_ == nullptr)
        {
          const auto buffer_size = size * (2 * size + w_size);
          J_rows_buffer_         = new IdxT[buffer_size];
          J_cols_buffer_         = new IdxT[buffer_size];
          J_vals_buffer_         = new RealT[buffer_size];
        }

        gather();
        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        const auto* ws = ws_.getData();
        nnz_           = 0;

        DfDy<Hygov, MemberFunctions::InternalResidual>::eval(
            this,
            size,
            size,
            residual_indices_.data(),
            variable_indices_.data(),
            y,
            yp,
            ws,
            J_rows_buffer_,
            J_cols_buffer_,
            J_vals_buffer_,
            nnz_);

        DfDyp<Hygov, MemberFunctions::InternalResidual>::eval(
            this,
            size,
            size,
            residual_indices_.data(),
            variable_indices_.data(),
            y,
            yp,
            ws,
            alpha_,
            J_rows_buffer_,
            J_cols_buffer_,
            J_vals_buffer_,
            nnz_);

        DfDw<Hygov, MemberFunctions::InternalResidual>::eval(
            this,
            size,
            w_size,
            residual_indices_.data(),
            ws_indices_.data(),
            y,
            yp,
            ws,
            J_rows_buffer_,
            J_cols_buffer_,
            J_vals_buffer_,
            nnz_);

        return this->constructCoo();
      }

      template class Hygov<double, long int>;
      template class Hygov<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
