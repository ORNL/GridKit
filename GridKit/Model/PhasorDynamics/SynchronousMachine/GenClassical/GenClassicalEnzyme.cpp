/**
 * @file GenClassicalEnzyme.cpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "GenClassicalImpl.hpp"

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
    int GenClassical<scalar_type, index_type>::evaluateJacobian()
    {
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

      if (J_rows_buffer_ == nullptr)
      {
        // Reserve space for the dense blocks.
        // The size of the buffer is the sum of maximum capacities of the blocks.
        // Enzyme will compute the appropriate nnz from sparsification.
        auto size        = static_cast<size_t>(size_);
        auto bus_size    = static_cast<size_t>(bus->size());
        auto signal_size = static_cast<size_t>(ws_.getSize());
        auto buffer_size = 2 * size * size + size * signal_size + 2 * size * bus_size;
        J_rows_buffer_   = new IdxT[buffer_size];
        J_cols_buffer_   = new IdxT[buffer_size];
        J_vals_buffer_   = new RealT[buffer_size];
      }

      nnz_ = 0;

      GridKit::Enzyme::Sparse::DfDy<GridKit::PhasorDynamics::GenClassical<ScalarT, IdxT>,
                                    GridKit::Enzyme::Sparse::MemberFunctions::InternalResidualWithSignal>::eval(this,
                                                                                                                static_cast<size_t>(f_.getSize()),
                                                                                                                static_cast<size_t>(y_.getSize()),
                                                                                                                (this->getResidualIndices()).data(),
                                                                                                                (this->getVariableIndices()).data(),
                                                                                                                y_.getData(),
                                                                                                                yp_.getData(),
                                                                                                                wb_.getData(),
                                                                                                                ws_.getData(),
                                                                                                                J_rows_buffer_,
                                                                                                                J_cols_buffer_,
                                                                                                                J_vals_buffer_,
                                                                                                                nnz_);

      GridKit::Enzyme::Sparse::DfDyp<GridKit::PhasorDynamics::GenClassical<ScalarT, IdxT>,
                                     GridKit::Enzyme::Sparse::MemberFunctions::InternalResidualWithSignal>::eval(this,
                                                                                                                 static_cast<size_t>(f_.getSize()),
                                                                                                                 static_cast<size_t>(y_.getSize()),
                                                                                                                 (this->getResidualIndices()).data(),
                                                                                                                 (this->getVariableIndices()).data(),
                                                                                                                 y_.getData(),
                                                                                                                 yp_.getData(),
                                                                                                                 wb_.getData(),
                                                                                                                 ws_.getData(),
                                                                                                                 alpha_,
                                                                                                                 J_rows_buffer_,
                                                                                                                 J_cols_buffer_,
                                                                                                                 J_vals_buffer_,
                                                                                                                 nnz_);

      GridKit::Enzyme::Sparse::DfDwb<GridKit::PhasorDynamics::GenClassical<ScalarT, IdxT>,
                                     GridKit::Enzyme::Sparse::MemberFunctions::InternalResidualWithSignal>::eval(this,
                                                                                                                 static_cast<size_t>(f_.getSize()),
                                                                                                                 static_cast<size_t>(bus->size()),
                                                                                                                 (this->getResidualIndices()).data(),
                                                                                                                 (bus->getVariableIndices()).data(),
                                                                                                                 y_.getData(),
                                                                                                                 yp_.getData(),
                                                                                                                 wb_.getData(),
                                                                                                                 ws_.getData(),
                                                                                                                 J_rows_buffer_,
                                                                                                                 J_cols_buffer_,
                                                                                                                 J_vals_buffer_,
                                                                                                                 nnz_);

      GridKit::Enzyme::Sparse::DfDws<GridKit::PhasorDynamics::GenClassical<ScalarT, IdxT>,
                                     GridKit::Enzyme::Sparse::MemberFunctions::InternalResidualWithSignal>::eval(this,
                                                                                                                 static_cast<size_t>(f_.getSize()),
                                                                                                                 static_cast<size_t>(ws_.getSize()),
                                                                                                                 (this->getResidualIndices()).data(),
                                                                                                                 ws_indices_.data(),
                                                                                                                 y_.getData(),
                                                                                                                 yp_.getData(),
                                                                                                                 wb_.getData(),
                                                                                                                 ws_.getData(),
                                                                                                                 J_rows_buffer_,
                                                                                                                 J_cols_buffer_,
                                                                                                                 J_vals_buffer_,
                                                                                                                 nnz_);

      GridKit::Enzyme::Sparse::DhDy<GridKit::PhasorDynamics::GenClassical<ScalarT, IdxT>,
                                    GridKit::Enzyme::Sparse::MemberFunctions::BusResidual>::eval(this,
                                                                                                 static_cast<size_t>(bus->size()),
                                                                                                 static_cast<size_t>(y_.getSize()),
                                                                                                 (bus->getResidualIndices()).data(),
                                                                                                 (this->getVariableIndices()).data(),
                                                                                                 y_.getData(),
                                                                                                 yp_.getData(),
                                                                                                 wb_.getData(),
                                                                                                 J_rows_buffer_,
                                                                                                 J_cols_buffer_,
                                                                                                 J_vals_buffer_,
                                                                                                 nnz_);

      this->constructCoo();

      return 0;
    }

    /**
     * @brief Add -(dF/dp)^T yB to the adjoint integrand with Enzyme
     */
    template <typename scalar_type, typename index_type>
    int GenClassical<scalar_type, index_type>::evaluateAdjointIntegrand()
    {
      using ModelT = GridKit::PhasorDynamics::GenClassical<ScalarT, IdxT>;
      using Fn     = GridKit::Enzyme::Sparse::MemberFunctions;

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

      GridKit::Enzyme::Sparse::DfDp<ModelT, Fn::InternalResidualWithSignal>::eval(
          this,
          static_cast<size_t>(f_.getSize()),
          y_.getData(),
          yp_.getData(),
          wb_.getData(),
          ws_.getData(),
          this->yB_.getData(),
          this->gB_.getData());

      GridKit::Enzyme::Sparse::DfDp<ModelT, Fn::BusResidual>::eval(
          this,
          static_cast<size_t>(bus->size()),
          y_.getData(),
          yp_.getData(),
          wb_.getData(),
          nullptr,
          bus->yB().getData(),
          this->gB_.getData());

      return 0;
    }

    // Available template instantiations
    template class GenClassical<double, long int>;
    template class GenClassical<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
