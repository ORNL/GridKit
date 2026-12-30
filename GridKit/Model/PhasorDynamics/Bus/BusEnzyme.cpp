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
     * @brief Jacobian evaluation experimental.
     *
     * This sets values to the fault admittance, zero when cleared. It is needed to get
     * the indices into the list of entries that will later be deduplicated.
     * Contributions to bus Jacobians from other components are stored in those components.
     *
     * @return int - error code
     */
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::evaluateJacobian()
    {
      if (J_rows_buffer_ == nullptr)
      {
        J_rows_buffer_ = new IdxT[4];
        J_cols_buffer_ = new IdxT[4];
        J_vals_buffer_ = new RealT[4];

        nnz_ = 4;
      }

      if (coo_jac_ == nullptr)
      {
        const auto* y_indices = y_indices_.getData();
        const auto* f_indices = f_indices_.getData();

        J_rows_buffer_[0] = f_indices[0];
        J_rows_buffer_[1] = f_indices[0];
        J_rows_buffer_[2] = f_indices[1];
        J_rows_buffer_[3] = f_indices[1];
        J_cols_buffer_[0] = y_indices[0];
        J_cols_buffer_[1] = y_indices[1];
        J_cols_buffer_[2] = y_indices[0];
        J_cols_buffer_[3] = y_indices[1];

        this->constructCoo();
      }

      J_vals_buffer_[0] = -fault_g_;
      J_vals_buffer_[1] = fault_b_;
      J_vals_buffer_[2] = -fault_b_;
      J_vals_buffer_[3] = -fault_g_;
      return 0;
    }

    // Available template instantiations
    template class BusBase<double, long int>;
    template class BusBase<double, size_t>;
    template class Bus<double, long int>;
    template class Bus<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
