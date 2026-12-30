#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "PipeImpl.hpp"

namespace GridKit::Gas
{
  /// Assemble the segment Jacobians in global residual and variable order.
  template <typename scalar_type, typename index_type>
  int Pipe<scalar_type, index_type>::evaluateJacobian()
  {
    if (J_rows_buffer_ == nullptr)
    {
      /// Each equation depends on three values and one time derivative.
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
      SegmentVariablesT y;
      SegmentResidualT  yp;
      const auto        num_equations = segmentVariables(k, y, yp);
      const bool        last          = num_equations < NUM_EQUATIONS;
      const auto        num_variables = last ? NUM_VARIABLES - 1 : NUM_VARIABLES;

      /// The end node owns the last pressure row. Its column still affects M1.
      std::array<IdxT, NUM_EQUATIONS> rows;
      std::array<IdxT, NUM_VARIABLES> cols;
      rows[M1] = this->getResidualIndex(localMassFlowIndex(k));
      rows[P2] = last ? INVALID_INDEX<IdxT> : this->getResidualIndex(k);
      cols[M1] = massFlowIndex(k);
      cols[P2] = pressureIndex(k + 1);
      cols[P1] = pressureIndex(k);
      cols[M2] = last ? INVALID_INDEX<IdxT> : massFlowIndex(k + 1);

      DfDy<Pipe, fn>::eval(this,
                           num_equations,
                           num_variables,
                           rows.data(),
                           cols.data(),
                           y.data(),
                           yp.data(),
                           nullptr,
                           J_rows_buffer_,
                           J_cols_buffer_,
                           J_vals_buffer_,
                           nnz_);
      DfDyp<Pipe, fn>::eval(this,
                            num_equations,
                            num_equations,
                            rows.data(),
                            cols.data(),
                            y.data(),
                            yp.data(),
                            nullptr,
                            alpha_,
                            J_rows_buffer_,
                            J_cols_buffer_,
                            J_vals_buffer_,
                            nnz_);
    }
    return this->constructCoo();
  }

  template class Pipe<double, long int>;
  template class Pipe<double, size_t>;
} // namespace GridKit::Gas
