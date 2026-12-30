/**
 * @file BranchEnzyme.cpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#include <algorithm>
#include <array>

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "BranchImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Differentiate both terminal injections with respect to the gathered voltages.
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::evaluateJacobian()
    {
      using namespace GridKit::Enzyme::Sparse;

      const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();

      // A signal-driven terminal has source columns but no local current rows.
      std::array<IdxT, NUM_CURRENTS> rows;
      rows.fill(INVALID_INDEX<IdxT>);
      std::ranges::copy(bus1->getResidualIndices(), rows.begin() + IR1);
      std::ranges::copy(bus2->getResidualIndices(), rows.begin() + IR2);

      if (J_rows_buffer_ == nullptr)
      {
        const auto buffer_size = rows.size() * ws_indices_.size();
        J_rows_buffer_         = new IdxT[buffer_size];
        J_cols_buffer_         = new IdxT[buffer_size];
        J_vals_buffer_         = new RealT[buffer_size];
      }

      gather();
      nnz_ = 0;
      DfDw<Branch, MemberFunctions::BusResidual>::eval(
          this,
          rows.size(),
          ws_indices_.size(),
          rows.data(),
          ws_indices_.data(),
          nullptr,
          nullptr,
          ws_.getData(),
          J_rows_buffer_,
          J_cols_buffer_,
          J_vals_buffer_,
          nnz_);
      return this->constructCoo();
    }

    // Available template instantiations
    template class Branch<double, long int>;
    template class Branch<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
