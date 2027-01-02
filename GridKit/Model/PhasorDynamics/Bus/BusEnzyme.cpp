/**
 * @file BusEnzyme.cpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#include "BusImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Jacobian of the bus current balance.
     *
     * Keep the voltage entries even when the fault is inactive.
     * Contributions to bus Jacobians from other components are stored in those components.
     *
     * @return int - error code
     */
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::evaluateJacobian()
    {
      const IdxT signal_index = ws_indices_[FAULT];
      if (coo_jac_ == nullptr)
      {
        J_rows_buffer_[0] = residual_indices_.at(0);
        J_rows_buffer_[1] = residual_indices_.at(0);
        J_rows_buffer_[2] = residual_indices_.at(1);
        J_rows_buffer_[3] = residual_indices_.at(1);
        J_cols_buffer_[0] = variable_indices_.at(0);
        J_cols_buffer_[1] = variable_indices_.at(1);
        J_cols_buffer_[2] = variable_indices_.at(0);
        J_cols_buffer_[3] = variable_indices_.at(1);

        nnz_ = 4;
        if (signal_index != INVALID_INDEX<IdxT>)
        {
          J_rows_buffer_[4] = residual_indices_.at(0);
          J_rows_buffer_[5] = residual_indices_.at(1);
          J_cols_buffer_[4] = signal_index;
          J_cols_buffer_[5] = signal_index;
          nnz_              = 6;
        }
        this->constructCoo();
      }

      const auto& port  = ports_.in[BusSignalInputs::fault];
      const auto  fault = port ? port.readSignal() : ScalarT{0.0};
      const auto  g     = fault * fault_g_;
      const auto  b     = fault * fault_b_;

      J_vals_buffer_[0] = -g;
      J_vals_buffer_[1] = b;
      J_vals_buffer_[2] = -b;
      J_vals_buffer_[3] = -g;

      if (signal_index != INVALID_INDEX<IdxT>)
      {
        // Current is linear in the fault input, so its derivative is the current at unit input.
        const auto*   y    = y_.getData();
        const ScalarT ws[] = {1.0};
        evaluateInternalResidual(y, nullptr, nullptr, ws, J_vals_buffer_ + 4);
      }
      return 0;
    }

    // Available template instantiations
    template class BusBase<double, long int>;
    template class BusBase<double, size_t>;
    template class Bus<double, long int>;
    template class Bus<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
