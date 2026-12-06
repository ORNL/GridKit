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
      /// Derivatives of the withdrawal and optional pressure output.
      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::evaluateJacobian()
      {
        if (this->J_rows_buffer_ == nullptr)
        {
          this->J_rows_buffer_ = new IdxT[3];
          this->J_cols_buffer_ = new IdxT[3];
          this->J_vals_buffer_ = new RealT[3];
        }
        this->nnz_          = 0;
        const auto addEntry = [this](IdxT row, IdxT column, RealT value)
        {
          this->J_rows_buffer_[this->nnz_] = row;
          this->J_cols_buffer_[this->nnz_] = column;
          this->J_vals_buffer_[this->nnz_] = value;
          ++this->nnz_;
        };
        const IdxT column = this->ws_indices_[0];
        if (bus_->size() > 0 && column != INVALID_INDEX<IdxT>)
        {
          addEntry(bus_->getResidualIndex(0), column, terminalFlow(ONE<RealT>));
        }
        if (ports_.out[GasLoadSignalOutputs::pgas])
        {
          const IdxT row = this->getResidualIndex(0);
          addEntry(row, this->getVariableIndex(0), -ONE<RealT> / PASCALS_PER_MPA);
          if (bus_->size() > 0)
          {
            addEntry(row, bus_->getVariableIndex(0), ONE<RealT>);
          }
        }
        return this->constructCoo();
      }

      // Available template instantiations
      template class GasLoad<double, long int>;
      template class GasLoad<double, size_t>;
    } // namespace Gas
  } // namespace PhasorDynamics
} // namespace GridKit
