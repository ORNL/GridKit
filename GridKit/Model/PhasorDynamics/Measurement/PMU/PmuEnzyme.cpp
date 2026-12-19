/**
 * @file PmuEnzyme.cpp
 * @brief Enzyme sparse Jacobian for the PMU model.
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/InternalJacobian.hpp>

#include "PmuImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Measurement
    {
      template <typename scalar_type, typename index_type>
      int Pmu<scalar_type, index_type>::evaluateJacobian()
      {
        constexpr auto n  = Utilities::enum_size<InternalVariablesT>();
        constexpr auto ns = 0;
        constexpr auto nb = 2;
        if (J_rows_buffer_ == nullptr)
        {
          constexpr auto capacity = n * (n + ns + nb);
          J_rows_buffer_          = new IdxT[capacity];
          J_cols_buffer_          = new IdxT[capacity];
          J_vals_buffer_          = new RealT[capacity];
        }
        const auto& bus     = bus_ports_.template get<PmuBuses::bus>();
        const auto* voltage = bus->size() ? bus->getVariableIndices().data() : nullptr;
        nnz_                = 0;
        Enzyme::Sparse::internalJacobian<n, ns, nb>(this, jacobian_rows_, y_.getData(), yp_.getData(), wb_.getData(), nullptr, alpha_, residual_indices_.data(), variable_indices_.data(), voltage, static_cast<const IdxT*>(nullptr), J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);
        this->constructCoo();

        return 0;
      }

      template class Pmu<double, long int>;
      template class Pmu<double, size_t>;
    } // namespace Measurement
  } // namespace PhasorDynamics
} // namespace GridKit
