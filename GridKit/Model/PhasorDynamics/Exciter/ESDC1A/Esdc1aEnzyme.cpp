/**
 * @file Esdc1aEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the ESDC1A exciter model.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/D2FDx2.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "Esdc1aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /**
       * @brief Assemble the sparse ESDC1A component Jacobian with Enzyme.
       *
       * Differentiates the internal residual with respect to internal states,
       * state derivatives, terminal-bus variables, and linked signal values,
       * then assembles the resulting entries in COO form.
       *
       * @pre allocate() has completed.
       * @pre evaluateResidual() has refreshed the interface buffers at the
       *      current state.
       * @pre Solver alpha and global variable and residual indices are set.
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::evaluateJacobian()
      {
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

        if (J_rows_buffer_ == nullptr)
        {
          auto size        = static_cast<size_t>(size_);
          auto bus_size    = static_cast<size_t>(bus->size());
          auto signal_size = static_cast<size_t>(ws_.getSize());
          auto buffer_size = 2 * size * size + size * bus_size + size * signal_size;
          J_rows_buffer_   = new IdxT[buffer_size];
          J_cols_buffer_   = new IdxT[buffer_size];
          J_vals_buffer_   = new RealT[buffer_size];
        }

        using ModelT = GridKit::PhasorDynamics::Exciter::Esdc1a<scalar_type, index_type>;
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
        this->constructCoo();

        return 0;
      }

      /**
       * @brief Add -(dF/dp)^T yB to the adjoint integrand with Enzyme
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::evaluateAdjointIntegrand()
      {
        using ModelT = GridKit::PhasorDynamics::Exciter::Esdc1a<ScalarT, IdxT>;
        using Fn     = GridKit::Enzyme::Sparse::MemberFunctions;

        GridKit::Enzyme::Sparse::DfDp<ModelT, Fn::InternalResidualWithSignal>::eval(
            this,
            static_cast<size_t>(f_.getSize()),
            y_.getData(),
            yp_.getData(),
            wb_.getData(),
            ws_.getData(),
            this->yB_.getData(),
            this->gB_.getData());

        return 0;
      }

      /**
       * @brief Hessian of yB^T F with Enzyme
       */
      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::evaluateAdjointHessian()
      {
        using ModelT = GridKit::PhasorDynamics::Exciter::Esdc1a<ScalarT, IdxT>;
        using Fn     = GridKit::Enzyme::Sparse::MemberFunctions;

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

        this->adjoint_hessian_.clear();

        GridKit::Enzyme::Sparse::D2FDx2<ModelT, Fn::InternalResidualWithSignal, Esdc1aInternalVariables, Esdc1aExternalVariables>::eval(
            this,
            variable_indices_,
            bus->getVariableIndices(),
            ws_indices_,
            y_.getData(),
            yp_.getData(),
            wb_.getData(),
            ws_.getData(),
            this->yB_.getData(),
            this->adjoint_hessian_);

        GridKit::Enzyme::Sparse::D2FDxDp<ModelT, Fn::InternalResidualWithSignal>::eval(
            this,
            static_cast<size_t>(f_.getSize()),
            variable_indices_,
            this->yp_offset_,
            bus->getVariableIndices(),
            ws_indices_,
            this->param_indices_,
            y_.getData(),
            yp_.getData(),
            wb_.getData(),
            ws_.getData(),
            this->yB_.getData(),
            this->adjoint_hessian_);

        return 0;
      }

      template class Esdc1a<double, long int>;
      template class Esdc1a<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
