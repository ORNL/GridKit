/**
 * @file VscdctEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the VSCDCT VSC DC line model.
 */

#include <algorithm>

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "VscdctImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /**
       * @brief Evaluate the sparse Jacobian with Enzyme
       *
       * @pre evaluateResidual() has refreshed the interface buffers at the current state.
       */
      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::evaluateJacobian()
      {
        const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();

        // An infinite bus has no variables, so its indices stay invalid
        const auto bus_size = static_cast<size_t>(wb_.getSize());
        std::ranges::copy(bus1->getVariableIndices(), wb_indices_.begin());
        std::ranges::copy(bus2->getVariableIndices(), wb_indices_.begin() + 2);
        std::ranges::copy(bus1->getResidualIndices(), h_indices_.begin());
        std::ranges::copy(bus2->getResidualIndices(), h_indices_.begin() + 2);

        if (J_rows_buffer_ == nullptr)
        {
          auto size        = static_cast<size_t>(size_);
          auto signal_size = static_cast<size_t>(ws_.getSize());
          auto buffer_size = 2 * size * size + 2 * size * bus_size + size * signal_size;
          J_rows_buffer_   = new IdxT[buffer_size];
          J_cols_buffer_   = new IdxT[buffer_size];
          J_vals_buffer_   = new RealT[buffer_size];
        }

        using ModelT = GridKit::PhasorDynamics::Converter::Vscdct<scalar_type, index_type>;
        using Fn     = GridKit::Enzyme::Sparse::MemberFunctions;

        nnz_ = 0;

        GridKit::Enzyme::Sparse::DfDy<ModelT, Fn::InternalResidualWithSignal>::eval(this,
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

        GridKit::Enzyme::Sparse::DfDyp<ModelT, Fn::InternalResidualWithSignal>::eval(this,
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

        GridKit::Enzyme::Sparse::DfDwb<ModelT, Fn::InternalResidualWithSignal>::eval(this,
                                                                                     static_cast<size_t>(f_.getSize()),
                                                                                     bus_size,
                                                                                     (this->getResidualIndices()).data(),
                                                                                     wb_indices_.data(),
                                                                                     y_.getData(),
                                                                                     yp_.getData(),
                                                                                     wb_.getData(),
                                                                                     ws_.getData(),
                                                                                     J_rows_buffer_,
                                                                                     J_cols_buffer_,
                                                                                     J_vals_buffer_,
                                                                                     nnz_);

        GridKit::Enzyme::Sparse::DfDws<ModelT, Fn::InternalResidualWithSignal>::eval(this,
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

        GridKit::Enzyme::Sparse::DhDy<ModelT, Fn::BusResidual>::eval(this,
                                                                     bus_size,
                                                                     static_cast<size_t>(y_.getSize()),
                                                                     h_indices_.data(),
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

      template class Vscdct<double, long int>;
      template class Vscdct<double, size_t>;
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
