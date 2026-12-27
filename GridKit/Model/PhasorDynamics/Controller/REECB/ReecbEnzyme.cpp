/**
 * @file ReecbEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the REECB electrical-control model.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "ReecbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /**
       * @brief Assemble the sparse REECB Jacobian with Enzyme.
       *
       * Differentiates the internal residual with respect to state, derivative,
       * terminal-bus, and linked signal variables, then constructs the model
       * COO matrix.
       *
       * @pre allocate() has sized the model and Jacobian index maps.
       * @pre setExternalVariableIndices() has run.
       * @pre The containing solver has set the current integration coefficient
       *      and global variable/residual indices.
       */
      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::evaluateJacobian()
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

        DfDy<Reecb, MemberFunctions::InternalResidual>::eval(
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

        DfDyp<Reecb, MemberFunctions::InternalResidual>::eval(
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

        DfDw<Reecb, MemberFunctions::InternalResidual>::eval(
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

      template class Reecb<double, long int>;
      template class Reecb<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
