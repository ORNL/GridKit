/**
 * @file ConstantSignalSourceEnzyme.cpp
 * @brief Enzyme derivatives of the constant signal source.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "ConstantSignalSourceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Evaluate the sparse Jacobian with Enzyme
     *
     * @return int - error code, 0 = success
     */
    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateJacobian()
    {
      using ModelT = GridKit::PhasorDynamics::ConstantSignalSource<ScalarT, IdxT>;
      using Fn     = GridKit::Enzyme::Sparse::MemberFunctions;

      if (J_rows_buffer_ == nullptr)
      {
        const auto size = static_cast<size_t>(size_);
        J_rows_buffer_  = new IdxT[size * size];
        J_cols_buffer_  = new IdxT[size * size];
        J_vals_buffer_  = new RealT[size * size];
      }

      nnz_ = 0;

      GridKit::Enzyme::Sparse::DfDy<ModelT, Fn::InternalResidual>::eval(
          this,
          static_cast<size_t>(f_.getSize()),
          static_cast<size_t>(y_.getSize()),
          (this->getResidualIndices()).data(),
          (this->getVariableIndices()).data(),
          y_.getData(),
          yp_.getData(),
          nullptr,
          J_rows_buffer_,
          J_cols_buffer_,
          J_vals_buffer_,
          nnz_);

      this->constructCoo();

      return 0;
    }

    /**
     * @brief Add -(dF/dp)^T yB to the adjoint integrand with Enzyme
     */
    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateAdjointIntegrand()
    {
      using ModelT = GridKit::PhasorDynamics::ConstantSignalSource<ScalarT, IdxT>;
      using Fn     = GridKit::Enzyme::Sparse::MemberFunctions;

      GridKit::Enzyme::Sparse::DfDp<ModelT, Fn::InternalResidual>::eval(
          this,
          static_cast<size_t>(f_.getSize()),
          y_.getData(),
          yp_.getData(),
          nullptr,
          nullptr,
          this->yB_.getData(),
          this->gB_.getData());

      return 0;
    }

    // Available template instantiations
    template class ConstantSignalSource<double, long int>;
    template class ConstantSignalSource<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
