/**
 * @file LoadZEnzyme.cpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "LoadZImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Assemble the load Jacobian after setExternalVariableIndices().
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::evaluateJacobian()
    {
      using namespace GridKit::Enzyme::Sparse;

      const auto& bus      = bus_ports_.template get<ModelDataT::Buses::bus>();
      const auto& bus_rows = bus->getResidualIndices();
      const auto  size     = static_cast<size_t>(size_);
      const auto  w_size   = ws_indices_.size();

      if (J_rows_buffer_ == nullptr)
      {
        const auto buffer_size = size * (size + w_size + bus_rows.size());
        J_rows_buffer_         = new IdxT[buffer_size];
        J_cols_buffer_         = new IdxT[buffer_size];
        J_vals_buffer_         = new RealT[buffer_size];
      }

      gather();
      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      const auto* ws = ws_.getData();
      nnz_           = 0;

      DfDy<LoadZ, MemberFunctions::InternalResidual>::eval(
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

      DfDw<LoadZ, MemberFunctions::InternalResidual>::eval(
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

      DfDy<LoadZ, MemberFunctions::BusResidual>::eval(
          this,
          bus_rows.size(),
          size,
          bus_rows.data(),
          variable_indices_.data(),
          y,
          yp,
          ws,
          J_rows_buffer_,
          J_cols_buffer_,
          J_vals_buffer_,
          nnz_);

      return this->constructCoo();
    }

    // Available template instantiations
    template class LoadZ<double, long int>;
    template class LoadZ<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
