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
    /// A signal-driven bus has voltage columns at the source and no local residual rows.
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::evaluateJacobian()
    {
      const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();

      const auto wb         = terminalInputs();
      const auto [vr1, vi1] = bus1->voltageIndices();
      const auto [vr2, vi2] = bus2->voltageIndices();
      const std::array<IdxT, NUM_INPUTS> cols{vr1, vi1, vr2, vi2};
      std::array<IdxT, NUM_CURRENTS>     rows;
      rows.fill(INVALID_INDEX<IdxT>);
      std::ranges::copy(bus1->getResidualIndices(), rows.begin() + IR1);
      std::ranges::copy(bus2->getResidualIndices(), rows.begin() + IR2);

      if (J_rows_buffer_ == nullptr)
      {
        const auto buffer_size = rows.size() * cols.size();
        J_rows_buffer_         = new IdxT[buffer_size];
        J_cols_buffer_         = new IdxT[buffer_size];
        J_vals_buffer_         = new RealT[buffer_size];
      }

      // Skip trailing fixed voltages without shifting the input indices.
      size_t n_var = cols.size();
      while (n_var > 0 && cols[n_var - 1] == INVALID_INDEX<IdxT>)
      {
        --n_var;
      }

      nnz_ = 0;
      using namespace GridKit::Enzyme::Sparse;
      DhDwb<Branch, MemberFunctions::BusResidual>::eval(
          this, rows.size(), n_var, rows.data(), cols.data(), nullptr, nullptr, wb.data(), J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
      return this->constructCoo();
    }

    // Available template instantiations
    template class Branch<double, long int>;
    template class Branch<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
