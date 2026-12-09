/**
 * @file LoadZEnzyme.cpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "LoadZImpl.hpp"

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
    int LoadZ<scalar_type, index_type>::evaluateJacobian()
    {
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

      if (J_rows_buffer_ == nullptr)
      {
        // Reserve space for the dense block.
        // Enzyme will compute the appropriate nnz from sparsification.
        auto bus_size    = static_cast<size_t>(bus->size());
        auto buffer_size = bus_size * bus_size;
        J_rows_buffer_   = new IdxT[buffer_size];
        J_cols_buffer_   = new IdxT[buffer_size];
        J_vals_buffer_   = new RealT[buffer_size];
      }

      nnz_ = 0;

      GridKit::Enzyme::Sparse::DhDwb<GridKit::PhasorDynamics::LoadZ<ScalarT, IdxT>,
                                     GridKit::Enzyme::Sparse::MemberFunctions::BusResidual>::eval(this,
                                                                                                  static_cast<size_t>(bus->size()),
                                                                                                  static_cast<size_t>((bus->y()).getSize()),
                                                                                                  (bus->getResidualIndices()).data(),
                                                                                                  (bus->getVariableIndices()).data(),
                                                                                                  y_.getData(),
                                                                                                  yp_.getData(),
                                                                                                  bus->y().getData(),
                                                                                                  J_rows_buffer_,
                                                                                                  J_cols_buffer_,
                                                                                                  J_vals_buffer_,
                                                                                                  nnz_);

      this->constructCoo();

      return 0;
    }

    // Available template instantiations
    template class LoadZ<double, long int>;
    template class LoadZ<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
