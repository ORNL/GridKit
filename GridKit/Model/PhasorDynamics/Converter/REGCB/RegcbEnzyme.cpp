/**
 * @file RegcbEnzyme.cpp
 * @brief Enzyme sparse Jacobian for the REGCB converter model.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/InternalJacobian.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "RegcbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /**
       * @brief Assemble the sparse component Jacobian with Enzyme.
       *
       * @pre evaluateResidual() has run at the current state.
       */
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::evaluateJacobian()
      {
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

        using ModelT      = Regcb<ScalarT, IdxT>;
        using Fn          = Enzyme::Sparse::MemberFunctions;
        constexpr auto n  = Utilities::enum_size<InternalVariablesT>();
        constexpr auto ns = Utilities::enum_size<ExternalVariablesT>();
        constexpr auto nb = 2;
        if (J_rows_buffer_ == nullptr)
        {
          constexpr auto capacity = n * (n + ns + nb) + 2 * n;
          J_rows_buffer_          = new IdxT[capacity];
          J_cols_buffer_          = new IdxT[capacity];
          J_vals_buffer_          = new RealT[capacity];
        }
        nnz_ = 0;
        Enzyme::Sparse::internalJacobian<n, ns, nb>(this, jacobian_rows_, y_.getData(), yp_.getData(), wb_.getData(), ws_.getData(), alpha_, residual_indices_.data(), variable_indices_.data(), bus->size() ? bus->getVariableIndices().data() : nullptr, ws_indices_.data(), J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
        GridKit::Enzyme::Sparse::DhDy<ModelT,
                                      Fn::BusResidual>::eval(this,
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

      template class Regcb<double, long int>;
      template class Regcb<double, size_t>;
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
