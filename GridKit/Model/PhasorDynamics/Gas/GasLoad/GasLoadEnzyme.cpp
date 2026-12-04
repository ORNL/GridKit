/**
 * @file GasLoadEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 */

#include "GasLoadImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Gas
    {
      /// The bus balance depends linearly on the driving signal's system variable.
      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::evaluateJacobian()
      {
        this->nnz_        = 0;
        const IdxT column = this->ws_indices_[0];
        if (bus_->size() > 0 && column != INVALID_INDEX<IdxT>)
        {
          if (this->J_rows_buffer_ == nullptr)
          {
            this->J_rows_buffer_ = new IdxT[1];
            this->J_cols_buffer_ = new IdxT[1];
            this->J_vals_buffer_ = new RealT[1];
          }
          this->J_rows_buffer_[0] = bus_->getResidualIndex(0);
          this->J_cols_buffer_[0] = column;
          this->J_vals_buffer_[0] = terminalFlow(ONE<RealT>);
          this->nnz_              = 1;
        }
        return this->constructCoo();
      }

      // Available template instantiations
      template class GasLoad<double, long int>;
      template class GasLoad<double, size_t>;
    } // namespace Gas
  } // namespace PhasorDynamics
} // namespace GridKit
