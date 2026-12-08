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
      const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();

      if (J_rows_buffer_ == nullptr)
      {
        // Reserve space for the dense blocks.
        // The size of the buffer is the sum of maximum capacities of the blocks.
        // Enzyme will compute the appropriate nnz from sparsification.
        auto bus1_size   = static_cast<size_t>(bus1->size());
        auto bus2_size   = static_cast<size_t>(bus2->size());
        auto buffer_size = (bus1_size + bus2_size) * (bus1_size + bus2_size + (controlled() ? 2 : 0));
        J_rows_buffer_   = new IdxT[buffer_size];
        J_cols_buffer_   = new IdxT[buffer_size];
        J_vals_buffer_   = new RealT[buffer_size];
      }

      nnz_ = 0;

      if (controlled())
      {
        using namespace GridKit::Enzyme::Sparse;
        using Model             = Branch<ScalarT, IdxT>;
        constexpr auto residual = MemberFunctions::BusResidualWithSignal;

        std::array<IdxT, 4> rows, columns;
        rows.fill(INVALID_INDEX<IdxT>);
        columns.fill(INVALID_INDEX<IdxT>);
        const std::array buses{bus1, bus2};
        for (size_t i = 0; i < buses.size(); ++i)
        {
          if (buses[i]->size() == 0)
            continue;
          std::copy_n(buses[i]->getResidualIndices().begin(), 2, rows.data() + 2 * i);
          std::copy_n(buses[i]->getVariableIndices().begin(), 2, columns.data() + 2 * i);
        }

        const std::array wb{Vr1(), Vi1(), Vr2(), Vi2()};
        const auto       ws = signalValues();
        DfDwb<Model, residual, true>::eval(this, rows.size(), wb.size(), rows.data(), columns.data(), y_.getData(), yp_.getData(), wb.data(), ws.data(), J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
        DfDws<Model, residual, true>::eval(this, rows.size(), ws.size(), rows.data(), this->ws_indices_.data(), y_.getData(), yp_.getData(), wb.data(), ws.data(), J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
        this->constructCoo();
        return 0;
      }

      // Bus 1 diagonal Jacobian block owned by the bus
      GridKit::Enzyme::Sparse::DhDwb<GridKit::PhasorDynamics::Branch<ScalarT, IdxT>,
                                     GridKit::Enzyme::Sparse::MemberFunctions::BusResidual11,
                                     true>::eval(this,
                                                 static_cast<size_t>(bus1->size()),
                                                 static_cast<size_t>((bus1->y()).getSize()),
                                                 (bus1->getResidualIndices()).data(),
                                                 (bus1->getVariableIndices()).data(),
                                                 y_.getData(),
                                                 yp_.getData(),
                                                 bus1->y().getData(),
                                                 J_rows_buffer_,
                                                 J_cols_buffer_,
                                                 J_vals_buffer_,
                                                 nnz_);

      // Bus 2 diagonal Jacobian block owned by the bus
      GridKit::Enzyme::Sparse::DhDwb<GridKit::PhasorDynamics::Branch<ScalarT, IdxT>,
                                     GridKit::Enzyme::Sparse::MemberFunctions::BusResidual22,
                                     true>::eval(this,
                                                 static_cast<size_t>(bus2->size()),
                                                 static_cast<size_t>((bus2->y()).getSize()),
                                                 (bus2->getResidualIndices()).data(),
                                                 (bus2->getVariableIndices()).data(),
                                                 y_.getData(),
                                                 yp_.getData(),
                                                 bus2->y().getData(),
                                                 J_rows_buffer_,
                                                 J_cols_buffer_,
                                                 J_vals_buffer_,
                                                 nnz_);

      // Off-diagonal Jacobian block (Bus2 variables) owned by the branch
      GridKit::Enzyme::Sparse::DhDwb<GridKit::PhasorDynamics::Branch<ScalarT, IdxT>,
                                     GridKit::Enzyme::Sparse::MemberFunctions::BusResidual12,
                                     true>::eval(this,
                                                 static_cast<size_t>(bus1->size()),
                                                 static_cast<size_t>((bus2->y()).getSize()),
                                                 (bus1->getResidualIndices()).data(),
                                                 (bus2->getVariableIndices()).data(),
                                                 y_.getData(),
                                                 yp_.getData(),
                                                 bus2->y().getData(),
                                                 J_rows_buffer_,
                                                 J_cols_buffer_,
                                                 J_vals_buffer_,
                                                 nnz_);

      // Off-diagonal Jacobian block (Bus1 variables) owned by the branch
      GridKit::Enzyme::Sparse::DhDwb<GridKit::PhasorDynamics::Branch<ScalarT, IdxT>,
                                     GridKit::Enzyme::Sparse::MemberFunctions::BusResidual21,
                                     true>::eval(this,
                                                 static_cast<size_t>(bus2->size()),
                                                 static_cast<size_t>((bus1->y()).getSize()),
                                                 (bus2->getResidualIndices()).data(),
                                                 (bus1->getVariableIndices()).data(),
                                                 y_.getData(),
                                                 yp_.getData(),
                                                 bus1->y().getData(),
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
