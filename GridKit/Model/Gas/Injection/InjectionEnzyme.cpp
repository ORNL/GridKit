#include "InjectionImpl.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  int Injection<scalar_type, index_type>::evaluateJacobian()
  {
    const auto& request = ports_.in[InjectionSignalInputs::m_inj];
    if (J_rows_buffer_ == nullptr)
    {
      J_rows_buffer_ = new IdxT[3];
      J_cols_buffer_ = new IdxT[3];
      J_vals_buffer_ = new RealT[3];
    }

    nnz_           = 0;
    const auto add = [&](IdxT column, RealT value)
    {
      if (column != INVALID_INDEX<IdxT>)
      {
        J_rows_buffer_[nnz_] = this->getResidualIndex(M);
        J_cols_buffer_[nnz_] = column;
        J_vals_buffer_[nnz_] = value;
        ++nnz_;
      }
    };
    add(this->getVariableIndex(M), -1);
    if (Preg_ > 0)
    {
      // Keep the pressure column on both sides of the delivery limit.
      add(node_.pressureIndex(), node_.pressure() < Preg_ ? request.readSignal() / Preg_ : 0);
    }
    add(request.signalVariableIndex(), deliveryFraction());
    return this->constructCoo();
  }

  template class Injection<double, long int>;
  template class Injection<double, size_t>;
} // namespace GridKit::Gas
