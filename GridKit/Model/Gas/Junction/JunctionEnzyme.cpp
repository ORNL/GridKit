#include "JunctionImpl.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  int Junction<scalar_type, index_type>::evaluateJacobian()
  {
    if (J_rows_buffer_ == nullptr)
    {
      const auto count = 1 + flows_.size();
      J_rows_buffer_   = new IdxT[count];
      J_cols_buffer_   = new IdxT[count];
      J_vals_buffer_   = new RealT[count];

      const auto row    = this->getResidualIndex(P);
      J_rows_buffer_[0] = row;
      J_cols_buffer_[0] = pressureIndex();
      nnz_              = 1;
      for (const auto& flow : flows_)
      {
        J_rows_buffer_[nnz_] = row;
        J_cols_buffer_[nnz_] = flow.variableIndex();
        J_vals_buffer_[nnz_] = flow.sign;
        ++nnz_;
      }
      this->constructCoo();
    }

    J_vals_buffer_[0] = -storage_slope_ * yp_.getData()[P] - alpha_ * this->storage(pressure());
    return 0;
  }

  template class Junction<double, long int>;
  template class Junction<double, size_t>;
} // namespace GridKit::Gas
