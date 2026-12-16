#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "Perc1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::evaluateJacobian()
    {
      using namespace GridKit::Enzyme::Sparse;
      using ModelT = Perc1<ScalarT, IdxT>;
      using Fn     = MemberFunctions;

      const auto& bus = bus_ports_.template get<Perc1Buses::bus>();
      const auto  n   = static_cast<size_t>(size_);
      const auto  nb  = static_cast<size_t>(bus->size());
      const auto  ns  = static_cast<size_t>(ws_.getSize());
      if (J_rows_buffer_ == nullptr)
      {
        const auto capacity = 2 * n * n + 2 * n * nb + n * ns;
        J_rows_buffer_      = new IdxT[capacity];
        J_cols_buffer_      = new IdxT[capacity];
        J_vals_buffer_      = new RealT[capacity];
      }

      const auto* rows = residual_indices_.data();
      const auto* cols = variable_indices_.data();
      auto*       y    = y_.getData();
      auto*       yp   = yp_.getData();
      auto*       wb   = wb_.getData();
      auto*       ws   = ws_.getData();

      nnz_ = 0;
      DfDy<ModelT, Fn::InternalResidualWithSignal>::eval(
          this, n, n, rows, cols, y, yp, wb, ws, J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
      DfDyp<ModelT, Fn::InternalResidualWithSignal>::eval(
          this, n, n, rows, cols, y, yp, wb, ws, alpha_, J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
      DfDwb<ModelT, Fn::InternalResidualWithSignal>::eval(
          this, n, nb, rows, bus->getVariableIndices().data(), y, yp, wb, ws, J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
      DfDws<ModelT, Fn::InternalResidualWithSignal>::eval(
          this, n, ns, rows, ws_indices_.data(), y, yp, wb, ws, J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
      DhDy<ModelT, Fn::BusResidual>::eval(
          this, nb, n, bus->getResidualIndices().data(), cols, y, yp, wb, J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);

      return this->constructCoo();
    }

    template class Perc1<double, long int>;
    template class Perc1<double, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
