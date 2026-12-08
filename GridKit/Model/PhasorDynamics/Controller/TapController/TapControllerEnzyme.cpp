/**
 * @file TapControllerEnzyme.cpp
 * @brief Enzyme sparse Jacobian for the tap controller model.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "TapControllerImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Differentiate the tap residual with respect to position, velocity, and bus voltage.
      template <typename scalar_type, typename index_type>
      int TapController<scalar_type, index_type>::evaluateJacobian()
      {
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        if (J_rows_buffer_ == nullptr)
        {
          const auto size        = static_cast<size_t>(size_);
          const auto bus_size    = static_cast<size_t>(bus->size());
          const auto buffer_size = 2 * size * size + size * bus_size;

          J_rows_buffer_ = new IdxT[buffer_size];
          J_cols_buffer_ = new IdxT[buffer_size];
          J_vals_buffer_ = new RealT[buffer_size];
        }

        using ModelT = GridKit::PhasorDynamics::Controller::TapController<scalar_type, index_type>;
        using Fn     = GridKit::Enzyme::Sparse::MemberFunctions;

        auto* wb = wb_.getData();
        wb[0]    = bus->Vr();
        wb[1]    = bus->Vi();
        nnz_     = 0;

        GridKit::Enzyme::Sparse::DfDy<ModelT, Fn::InternalResidualWithSignal, true>::eval(
            this,
            static_cast<size_t>(f_.getSize()),
            static_cast<size_t>(y_.getSize()),
            this->getResidualIndices().data(),
            this->getVariableIndices().data(),
            y_.getData(),
            yp_.getData(),
            wb,
            nullptr,
            J_rows_buffer_,
            J_cols_buffer_,
            J_vals_buffer_,
            nnz_);

        GridKit::Enzyme::Sparse::DfDyp<ModelT, Fn::InternalResidualWithSignal, true>::eval(
            this,
            static_cast<size_t>(f_.getSize()),
            static_cast<size_t>(y_.getSize()),
            this->getResidualIndices().data(),
            this->getVariableIndices().data(),
            y_.getData(),
            yp_.getData(),
            wb,
            nullptr,
            alpha_,
            J_rows_buffer_,
            J_cols_buffer_,
            J_vals_buffer_,
            nnz_);

        GridKit::Enzyme::Sparse::DfDwb<ModelT, Fn::InternalResidualWithSignal, true>::eval(
            this,
            static_cast<size_t>(f_.getSize()),
            static_cast<size_t>(bus->size()),
            this->getResidualIndices().data(),
            bus->getVariableIndices().data(),
            y_.getData(),
            yp_.getData(),
            wb,
            nullptr,
            J_rows_buffer_,
            J_cols_buffer_,
            J_vals_buffer_,
            nnz_);

        this->constructCoo();

        return 0;
      }

      template class TapController<double, long int>;
      template class TapController<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
