/**
 * @file DefiniteTimeRelayEnzyme.cpp
 * @brief Sparse relay Jacobian for direct and computed measurements.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "DefiniteTimeRelayImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int DefiniteTimeRelay<scalar_type, index_type>::evaluateJacobian()
      {
        using namespace GridKit::Enzyme::Sparse;
        constexpr auto residual = MemberFunctions::InternalResidualWithSignal;

        if (J_rows_buffer_ == nullptr)
        {
          const auto buffer_size = NUM_STATES * (2 * NUM_STATES + ports_.maxInputNnz());
          J_rows_buffer_         = new IdxT[buffer_size];
          J_cols_buffer_         = new IdxT[buffer_size];
          J_vals_buffer_         = new RealT[buffer_size];
        }

        const auto  size = static_cast<size_t>(size_);
        auto        ws   = measurements();
        auto*       y    = y_.getData();
        auto*       yp   = yp_.getData();
        const auto* rows = residual_indices_.data();
        const auto* cols = variable_indices_.data();

        nnz_ = 0;
        DfDy<DefiniteTimeRelay, residual>::eval(
            this, size, size, rows, cols, y, yp, nullptr, ws.data(), J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
        DfDyp<DefiniteTimeRelay, residual>::eval(
            this, size, size, rows, cols, y, yp, nullptr, ws.data(), alpha_, J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
        DfDws<DefiniteTimeRelay, residual>::template eval<NUM_STATES>(
            this, ports_.in, nullptr, ws, J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);

        return this->constructCoo();
      }

      template class DefiniteTimeRelay<double, long int>;
      template class DefiniteTimeRelay<double, size_t>;
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
