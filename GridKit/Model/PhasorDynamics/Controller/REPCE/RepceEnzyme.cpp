/**
 * @file RepceEnzyme.cpp
 * @brief Enzyme sparse Jacobian for the REPCE model.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/InternalJacobian.hpp>

#include "RepceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /**
       * @brief Assemble the sparse REPCE Jacobian with Enzyme.
       *
       * Differentiates the internal residual with respect to state, derivative,
       * bus, and linked signal variables, then constructs the model
       * COO matrix.
       *
       * @pre allocate() has sized the model and Jacobian index maps.
       * @pre evaluateResidual() has refreshed the current bus/signal values and
       *      signal indices.
       * @pre The containing solver has set the current integration coefficient
       *      and global variable/residual indices.
       */
      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::evaluateJacobian()
      {
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

        const auto     n  = static_cast<size_t>(size_);
        const auto     ns = inputs + units_ - 1;
        constexpr auto nb = 2;
        if (J_rows_buffer_ == nullptr)
        {
          const auto storage = n * (n + ns + nb);
          J_rows_buffer_     = new IdxT[storage];
          J_cols_buffer_     = new IdxT[storage];
          J_vals_buffer_     = new RealT[storage];
        }
        nnz_ = 0;
        Enzyme::Sparse::internalJacobian<capacity, signal_capacity, nb>(this, jacobian_rows_, y_.getData(), yp_.getData(), wb_.getData(), ws_.getData(), alpha_, residual_indices_.data(), variable_indices_.data(), bus->size() ? bus->getVariableIndices().data() : nullptr, ws_indices_.data(), J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_, n, ns);
        this->constructCoo();

        return 0;
      }

      template class Repce<double, long int>;
      template class Repce<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
