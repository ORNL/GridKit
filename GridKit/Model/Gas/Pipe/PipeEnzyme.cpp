#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "PipeImpl.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  int Pipe<scalar_type, index_type>::evaluateJacobian()
  {
    if (J_rows_buffer_ == nullptr)
    {
      // Each equation depends on three values and one time derivative.
      const auto capacity = 4 * static_cast<size_t>(size_);
      J_rows_buffer_      = new IdxT[capacity];
      J_cols_buffer_      = new IdxT[capacity];
      J_vals_buffer_      = new RealT[capacity];
    }

    using namespace Enzyme::Sparse;
    constexpr auto fn = MemberFunctions::InternalResidual;

    nnz_ = 0;
    for (IdxT k = 0; k < segments_; ++k)
    {
      ScalarT    y[4], yp[2];
      const auto num_equations = segmentVariables(k, y, yp);
      const bool last          = num_equations == 1;
      const IdxT rows[]        = {this->getResidualIndex(localMassFlowIndex(k)), last ? INVALID_INDEX<IdxT> : this->getResidualIndex(k)};
      const IdxT cols[]        = {massFlowIndex(k), pressureIndex(k + 1), pressureIndex(k), last ? INVALID_INDEX<IdxT> : massFlowIndex(k + 1)};

      DfDy<Pipe, fn>::eval(this, num_equations, num_equations + 2, rows, cols, y, yp, nullptr, J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
      DfDyp<Pipe, fn>::eval(this, num_equations, num_equations, rows, cols, y, yp, nullptr, alpha_, J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
    }
    return this->constructCoo();
  }

  template class Pipe<double, long int>;
  template class Pipe<double, size_t>;
} // namespace GridKit::Gas
