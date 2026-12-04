/**
 * @file Ggov1Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the GGOV1 governor model.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "Ggov1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /**
       * @brief Assemble the sparse GGOV1 Jacobian with Enzyme.
       *
       * Differentiates the internal residual with respect to state, derivative,
       * and linked signal variables, then constructs the model COO matrix.
       *
       * @pre allocate() has sized the model and Jacobian index maps.
       * @pre evaluateResidual() has refreshed the current signal values and
       *      signal indices.
       * @pre The containing solver has set the current integration coefficient
       *      and global variable/residual indices.
       */
      template <typename scalar_type, typename index_type>
      int Ggov1<scalar_type, index_type>::evaluateJacobian()
      {
        if (this->J_rows_buffer_ == nullptr)
        {
          auto size            = static_cast<size_t>(this->size_);
          auto signal_size     = static_cast<size_t>(this->ws_.getSize());
          auto buffer_size     = 2 * size * size + size * signal_size;
          this->J_rows_buffer_ = new IdxT[buffer_size];
          this->J_cols_buffer_ = new IdxT[buffer_size];
          this->J_vals_buffer_ = new RealT[buffer_size];
        }

        using ModelT = Ggov1<scalar_type, index_type>;
        using Fn     = GridKit::Enzyme::Sparse::MemberFunctions;

        this->nnz_ = 0;

        GridKit::Enzyme::Sparse::DfDy<ModelT, Fn::InternalResidualWithSignal>::eval(this,
                                                                                    static_cast<size_t>(this->f_.getSize()),
                                                                                    static_cast<size_t>(this->y_.getSize()),
                                                                                    (this->getResidualIndices()).data(),
                                                                                    (this->getVariableIndices()).data(),
                                                                                    this->y_.getData(),
                                                                                    this->yp_.getData(),
                                                                                    nullptr,
                                                                                    this->ws_.getData(),
                                                                                    this->J_rows_buffer_,
                                                                                    this->J_cols_buffer_,
                                                                                    this->J_vals_buffer_,
                                                                                    this->nnz_);

        GridKit::Enzyme::Sparse::DfDyp<ModelT, Fn::InternalResidualWithSignal>::eval(this,
                                                                                     static_cast<size_t>(this->f_.getSize()),
                                                                                     static_cast<size_t>(this->y_.getSize()),
                                                                                     (this->getResidualIndices()).data(),
                                                                                     (this->getVariableIndices()).data(),
                                                                                     this->y_.getData(),
                                                                                     this->yp_.getData(),
                                                                                     nullptr,
                                                                                     this->ws_.getData(),
                                                                                     this->alpha_,
                                                                                     this->J_rows_buffer_,
                                                                                     this->J_cols_buffer_,
                                                                                     this->J_vals_buffer_,
                                                                                     this->nnz_);

        GridKit::Enzyme::Sparse::DfDws<ModelT, Fn::InternalResidualWithSignal>::eval(this,
                                                                                     static_cast<size_t>(this->f_.getSize()),
                                                                                     static_cast<size_t>(this->ws_.getSize()),
                                                                                     (this->getResidualIndices()).data(),
                                                                                     this->ws_indices_.data(),
                                                                                     this->y_.getData(),
                                                                                     this->yp_.getData(),
                                                                                     nullptr,
                                                                                     this->ws_.getData(),
                                                                                     this->J_rows_buffer_,
                                                                                     this->J_cols_buffer_,
                                                                                     this->J_vals_buffer_,
                                                                                     this->nnz_);
        this->constructCoo();

        return 0;
      }

      // Instantiate the real-scalar models here once Enzyme can see the residual definition.
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
