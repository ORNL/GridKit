/**
 * @file ReeceEnzyme.cpp
 * @brief Enzyme sparse Jacobian for the REECE model.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/InternalJacobian.hpp>

#include "ReeceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /**
       * @brief Assemble the sparse REECE Jacobian with Enzyme.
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
      int Reece<scalar_type, index_type>::evaluateJacobian()
      {
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

        constexpr auto n  = Utilities::enum_size<InternalVariablesT>();
        constexpr auto ns = Utilities::enum_size<ExternalVariablesT>();
        constexpr auto nb = 2;
        if (J_rows_buffer_ == nullptr)
        {
          constexpr auto capacity = n * (n + ns + nb);
          J_rows_buffer_          = new IdxT[capacity];
          J_cols_buffer_          = new IdxT[capacity];
          J_vals_buffer_          = new RealT[capacity];
        }
        nnz_ = 0;
        Enzyme::Sparse::internalJacobian<n, ns, nb>(this, jacobian_rows_, y_.getData(), yp_.getData(), wb_.getData(), ws_.getData(), alpha_, residual_indices_.data(), variable_indices_.data(), bus->size() ? bus->getVariableIndices().data() : nullptr, ws_indices_.data(), J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
        this->constructCoo();

        return 0;
      }

      template class Reece<double, long int>;
      template class Reece<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
