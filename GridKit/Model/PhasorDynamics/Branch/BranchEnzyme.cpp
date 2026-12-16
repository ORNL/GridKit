/**
 * @file BranchEnzyme.cpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#include <algorithm>

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "BranchImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    auto Branch<scalar_type, index_type>::currentJacobian(
        const std::array<IdxT, NUM_CURRENTS>& rows, IdxT* row_indices, IdxT* col_indices, RealT* values) -> IdxT
    {
      const auto wb   = terminalInputs();
      const auto cols = terminalIndices();

      // Skip trailing constants without shifting the input indices.
      size_t n_var = cols.size();
      while (n_var > 0 && cols[n_var - 1] == INVALID_INDEX<IdxT>)
      {
        --n_var;
      }

      IdxT nnz = 0;
      using namespace GridKit::Enzyme::Sparse;
      DhDwb<Branch, MemberFunctions::BusResidual>::eval(
          this, rows.size(), n_var, rows.data(), cols.data(), nullptr, nullptr, wb.data(), row_indices, col_indices, values, nnz);
      return nnz;
    }

    /// A signal-driven bus has voltage columns at the source and no local residual rows.
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::evaluateJacobian()
    {
      const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();

      std::array<IdxT, NUM_CURRENTS> rows;
      rows.fill(INVALID_INDEX<IdxT>);
      std::ranges::copy(bus1->getResidualIndices(), rows.begin() + IR1);
      std::ranges::copy(bus2->getResidualIndices(), rows.begin() + IR2);

      if (J_rows_buffer_ == nullptr)
      {
        const auto buffer_size = rows.size() * NUM_INPUTS;
        J_rows_buffer_         = new IdxT[buffer_size];
        J_cols_buffer_         = new IdxT[buffer_size];
        J_vals_buffer_         = new RealT[buffer_size];
      }

      nnz_ = currentJacobian(rows, J_rows_buffer_, J_cols_buffer_, J_vals_buffer_);
      return this->constructCoo();
    }

    // Available template instantiations
    template class Branch<double, long int>;
    template class Branch<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
