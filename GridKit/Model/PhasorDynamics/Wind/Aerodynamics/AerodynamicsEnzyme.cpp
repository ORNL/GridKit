/**
 * @file AerodynamicsEnzyme.cpp
 * @brief Enzyme sparse Jacobian for the Aerodynamics model.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/InternalJacobian.hpp>

#include "AerodynamicsImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      template <typename scalar_type, typename index_type>
      int Aerodynamics<scalar_type, index_type>::evaluateJacobian()
      {
        constexpr auto n  = Utilities::enum_size<InternalVariablesT>();
        constexpr auto ns = Utilities::enum_size<ExternalVariablesT>();
        constexpr auto nb = 0;
        if (J_rows_buffer_ == nullptr)
        {
          constexpr auto capacity = n * (n + ns + nb);
          J_rows_buffer_          = new IdxT[capacity];
          J_cols_buffer_          = new IdxT[capacity];
          J_vals_buffer_          = new RealT[capacity];
        }
        nnz_ = 0;
        Enzyme::Sparse::internalJacobian<n, ns, nb>(this, jacobian_rows_, y_.getData(), yp_.getData(), nullptr, ws_.getData(), alpha_, residual_indices_.data(), variable_indices_.data(), nullptr, ws_indices_.data(), J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
        this->constructCoo();

        return 0;
      }

      template class Aerodynamics<double, long int>;
      template class Aerodynamics<double, size_t>;
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
