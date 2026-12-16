/**
 * @file InverseTimeRelayEnzyme.cpp
 * @brief Inverse-time relay Enzyme Jacobian.
 */

#include <array>

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "InverseTimeRelayImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::evaluateJacobian()
      {
        using namespace GridKit::Enzyme::Sparse;
        constexpr auto fn   = MemberFunctions::InternalResidualWithSignal;
        constexpr auto size = Utilities::enum_size<InternalVariablesT>();
        readInputs();
        const std::array gradients{
            ports_.in[SignalInputsT::input_real].derivatives(),
            ports_.in[SignalInputsT::input_imag].derivatives(),
        };

        if (J_rows_buffer_ == nullptr)
        {
          const auto capacity = 2 * size * size + gradients[INPUT_REAL].size() + gradients[INPUT_IMAG].size();
          J_rows_buffer_      = new IdxT[capacity];
          J_cols_buffer_      = new IdxT[capacity];
          J_vals_buffer_      = new RealT[capacity];
        }

        nnz_ = 0;
        DfDy<InverseTimeRelay, fn>::eval(this,
                                         size,
                                         static_cast<size_t>(y_.getSize()),
                                         residual_indices_.data(),
                                         variable_indices_.data(),
                                         y_.getData(),
                                         yp_.getData(),
                                         nullptr,
                                         ws_.getData(),
                                         J_rows_buffer_,
                                         J_cols_buffer_,
                                         J_vals_buffer_,
                                         nnz_);
        DfDyp<InverseTimeRelay, fn>::eval(this,
                                          size,
                                          static_cast<size_t>(yp_.getSize()),
                                          residual_indices_.data(),
                                          variable_indices_.data(),
                                          y_.getData(),
                                          yp_.getData(),
                                          nullptr,
                                          ws_.getData(),
                                          alpha_,
                                          J_rows_buffer_,
                                          J_cols_buffer_,
                                          J_vals_buffer_,
                                          nnz_);
        // Only the travel equation depends on the input signals.
        DfDws<InverseTimeRelay, fn>::template evalRow<size, X>(this,
                                                               residual_indices_.data(),
                                                               gradients,
                                                               y_.getData(),
                                                               yp_.getData(),
                                                               nullptr,
                                                               ws_.getData(),
                                                               J_rows_buffer_,
                                                               J_cols_buffer_,
                                                               J_vals_buffer_,
                                                               nnz_);
        return this->constructCoo();
      }

      template class InverseTimeRelay<double, long int>;
      template class InverseTimeRelay<double, size_t>;
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
