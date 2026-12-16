#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "CompressorImpl.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  int Compressor<scalar_type, index_type>::evaluateJacobian()
  {
    const ScalarT y[]    = {pressure(), suction_.pressure()};
    const IdxT    cols[] = {pressureIndex(), suction_.pressureIndex()};
    if (J_rows_buffer_ == nullptr)
    {
      J_rows_buffer_ = new IdxT[std::size(cols)];
      J_cols_buffer_ = new IdxT[std::size(cols)];
      J_vals_buffer_ = new RealT[std::size(cols)];
    }

    using namespace Enzyme::Sparse;
    nnz_ = 0;
    DfDy<Compressor, MemberFunctions::InternalResidual>::eval(this, static_cast<size_t>(size_), static_cast<size_t>(size_) + 1, residual_indices_.data(), cols, y, nullptr, nullptr, J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
    return this->constructCoo();
  }

  template class Compressor<double, long int>;
  template class Compressor<double, size_t>;
} // namespace GridKit::Gas
