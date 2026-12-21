
#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "LoadZIPImpl.hpp"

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
    int LoadZIP<scalar_type, index_type>::evaluateJacobian()
    {
      const auto& bus      = bus_ports_.template get<ModelDataT::Buses::bus>();
      const auto  bus_size = static_cast<size_t>(bus->size());

      if (J_rows_buffer_ == nullptr)
      {
        const auto buffer_size = bus_size * bus_size;
        J_rows_buffer_         = new IdxT[buffer_size];
        J_cols_buffer_         = new IdxT[buffer_size];
        J_vals_buffer_         = new RealT[buffer_size];
      }

      nnz_ = 0;

      GridKit::Enzyme::Sparse::DhDwb<GridKit::PhasorDynamics::LoadZIP<ScalarT, IdxT>,
                                     GridKit::Enzyme::Sparse::MemberFunctions::BusResidual>::eval(this,
                                                                                                  bus_size,
                                                                                                  bus_size,
                                                                                                  (bus->getResidualIndices()).data(),
                                                                                                  (bus->getVariableIndices()).data(),
                                                                                                  nullptr,
                                                                                                  nullptr,
                                                                                                  bus->y().getData(),
                                                                                                  J_rows_buffer_,
                                                                                                  J_cols_buffer_,
                                                                                                  J_vals_buffer_,
                                                                                                  nnz_);

      this->constructCoo();

      return 0;
    }

    // Available template instantiations
    template class LoadZIP<double, long int>;
    template class LoadZIP<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
