/**
 * @file BranchEnzyme.cpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "BranchImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Jacobian evaluation experimental
     *
     * @return int - error code, 0 = success
     */
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::evaluateJacobian()
    {
      using ModelT = Branch<ScalarT, IdxT>;
      using Fn     = GridKit::Enzyme::Sparse::MemberFunctions;

      const auto w_size = static_cast<size_t>(w_size_);
      const auto h_size = static_cast<size_t>(h_size_);

      if (J_rows_buffer_ == nullptr)
      {
        const auto buffer_size = (w_size + 1) * h_size;

        J_rows_buffer_ = new IdxT[buffer_size];
        J_cols_buffer_ = new IdxT[buffer_size];
        J_vals_buffer_ = new RealT[buffer_size];
      }

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      const auto* w  = w_.getData();

      const auto* w_indices = w_indices_.getData();
      const auto* h_indices = h_indices_.getData();

      nnz_ = 0;

      const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();

      std::array<IdxT, Utilities::enum_size<BranchCouplingTerms>()> rows;
      for (auto output : Utilities::enum_values<BranchSignalOutputs>())
      {
        const auto i = static_cast<size_t>(output);
        rows[i]      = h_indices[i];

        const auto& bus = i < IR2 ? bus1 : bus2;
        if (!ports_.out[output] || bus->size() == 0)
        {
          continue;
        }

        // Standalone branches have no system index for a computed signal.
        const auto row = bus->getResidualIndex(static_cast<IdxT>(i % 2));
        if (rows[i] == INVALID_INDEX<IdxT>)
        {
          rows[i] = row;
          continue;
        }

        // The published current also enters the bus balance with unit weight.
        J_rows_buffer_[nnz_] = row;
        J_cols_buffer_[nnz_] = rows[i];
        J_vals_buffer_[nnz_] = ONE<RealT>;
        ++nnz_;
      }

      GridKit::Enzyme::Sparse::DhDw<ModelT, Fn::CouplingResidual>::eval(
          this,
          h_size,
          w_size,
          rows.data(),
          w_indices,
          y,
          yp,
          w,
          J_rows_buffer_,
          J_cols_buffer_,
          J_vals_buffer_,
          nnz_);

      this->constructCoo();

      return 0;
    }

    // Available template instantiations
    template class Branch<double, long int>;
    template class Branch<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
