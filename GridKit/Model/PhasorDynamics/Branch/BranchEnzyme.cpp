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
    /**
     * @brief Differentiate both terminal currents with respect to voltages and trip signals.
     *
     * @return int - error code, 0 = success
     */
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::evaluateJacobian()
    {
      using namespace GridKit::Enzyme::Sparse;

      // A time-dependent trip can change the voltage derivatives without owning a column.
      if (this->coo_jac_ && !ports_.in[BranchSignalInputs::trip1] && !ports_.in[BranchSignalInputs::trip2])
      {
        return 0;
      }

      const auto& bus1      = bus_ports_.template get<BranchBuses::bus1>();
      const auto& bus2      = bus_ports_.template get<BranchBuses::bus2>();
      const auto [vr1, vi1] = bus1->voltageIndices();
      const auto [vr2, vi2] = bus2->voltageIndices();

      const auto w = terminalInputs();

      std::array<IdxT, 6> cols{vr1, vi1, vr2, vi2, INVALID_INDEX<IdxT>, INVALID_INDEX<IdxT>};
      std::ranges::copy(ws_indices_, cols.begin() + TRIP1);
      std::array<IdxT, 4> rows;
      rows.fill(INVALID_INDEX<IdxT>);
      std::ranges::copy(bus1->getResidualIndices(), rows.begin() + IR1);
      std::ranges::copy(bus2->getResidualIndices(), rows.begin() + IR2);

      if (!J_rows_buffer_)
      {
        const auto num_rows = bus1->getResidualIndices().size() + bus2->getResidualIndices().size();
        const auto num_cols = cols.size() - static_cast<size_t>(std::ranges::count(cols, INVALID_INDEX<IdxT>));
        const auto capacity = num_rows * num_cols;
        J_rows_buffer_      = new IdxT[capacity];
        J_cols_buffer_      = new IdxT[capacity];
        J_vals_buffer_      = new RealT[capacity];
      }

      const size_t n = TRIP1 + ws_indices_.size();
      nnz_           = 0;
      DhDwb<Branch, MemberFunctions::BusResidual>::eval(
          this, rows.size(), n, rows.data(), cols.data(), nullptr, nullptr, w.data(), J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
      return this->constructCoo();
    }

    // Available template instantiations
    template class Branch<double, long int>;
    template class Branch<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
