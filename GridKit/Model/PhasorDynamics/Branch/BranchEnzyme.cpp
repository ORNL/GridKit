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
    /// Seed one terminal current and differentiate the bus contribution before
    /// mapping it to bus rows. Fixed-voltage buses have no residual rows.
    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::evaluateOutputJacobian(SignalOutputsT output, std::span<DerivativeT> derivatives)
    {
      using namespace GridKit::Enzyme::Sparse;
      using Wrapper = ModelWrapper<Branch, MemberFunctions::BusResidual>;

      if (ws_indices_.empty())
      {
        setSignalIndices();
      }
      auto        w       = terminalInputs();
      const auto& columns = ws_indices_;
      ScalarT     dw[NUM_TERMINAL_INPUTS]{};
      ScalarT     h[NUM_CURRENTS]{}, dh[NUM_CURRENTS]{};
      dh[static_cast<size_t>(output)] = ONE<RealT>;

      __enzyme_autodiff<void>((void*) Wrapper::eval,
                              enzyme_const,
                              this,
                              enzyme_const,
                              nullptr,
                              enzyme_const,
                              nullptr,
                              enzyme_dup,
                              w.data(),
                              dw,
                              enzyme_dup,
                              h,
                              dh);

      for (size_t j = 0; j < columns.size(); ++j)
      {
        derivatives[j] = {columns[j], dw[j]};
      }
    }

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

      // The four existing blocks suffice when both voltages are bus-owned or fixed.
      const bool coupled = hasSignalInputs();

      if (J_rows_buffer_ == nullptr)
      {
        // Reserve space for the dense blocks.
        // The size of the buffer is the sum of maximum capacities of the blocks.
        // Enzyme will compute the appropriate nnz from sparsification.
        auto bus1_size   = static_cast<size_t>(bus1->size());
        auto bus2_size   = static_cast<size_t>(bus2->size());
        auto buffer_size = coupled ? NUM_CURRENTS * NUM_TERMINAL_INPUTS : (bus1_size + bus2_size) * (bus1_size + bus2_size);
        J_rows_buffer_   = new IdxT[buffer_size];
        J_cols_buffer_   = new IdxT[buffer_size];
        J_vals_buffer_   = new RealT[buffer_size];
      }

      nnz_ = 0;

      if (coupled)
      {
        if (ws_indices_.empty())
        {
          setSignalIndices();
        }
        const auto                     w    = terminalInputs();
        const auto&                    cols = ws_indices_;
        std::array<IdxT, NUM_CURRENTS> rows;
        rows.fill(INVALID_INDEX<IdxT>);
        if (bus1->size() != 0)
        {
          std::copy_n(bus1->getResidualIndices().begin(), 2, rows.begin());
        }
        if (bus2->size() != 0)
        {
          std::copy_n(bus2->getResidualIndices().begin(), 2, rows.begin() + IR2);
        }

        // Skip trailing fixed voltages and unattached trips when seeding columns.
        size_t n_var = cols.size();
        while (n_var > 0 && cols[n_var - 1] == INVALID_INDEX<IdxT>)
        {
          --n_var;
        }

        using namespace GridKit::Enzyme::Sparse;
        DhDwb<Branch, MemberFunctions::BusResidual>::eval(
            this, rows.size(), n_var, rows.data(), cols.data(), nullptr, nullptr, w.data(), J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);

        // Enzyme skips invalid columns. A bus without equations also has no rows.
        IdxT kept = 0;
        for (IdxT i = 0; i < nnz_; ++i)
        {
          if (J_rows_buffer_[i] != INVALID_INDEX<IdxT>)
          {
            J_rows_buffer_[kept] = J_rows_buffer_[i];
            J_cols_buffer_[kept] = J_cols_buffer_[i];
            J_vals_buffer_[kept] = J_vals_buffer_[i];
            ++kept;
          }
        }
        nnz_ = kept;
        return this->constructCoo();
      }

      // Bus 1 diagonal Jacobian block owned by the bus
      GridKit::Enzyme::Sparse::DhDwb<GridKit::PhasorDynamics::Branch<ScalarT, IdxT>,
                                     GridKit::Enzyme::Sparse::MemberFunctions::BusResidual11>::eval(this,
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
                                     GridKit::Enzyme::Sparse::MemberFunctions::BusResidual22>::eval(this,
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
                                     GridKit::Enzyme::Sparse::MemberFunctions::BusResidual12>::eval(this,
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
                                     GridKit::Enzyme::Sparse::MemberFunctions::BusResidual21>::eval(this,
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
