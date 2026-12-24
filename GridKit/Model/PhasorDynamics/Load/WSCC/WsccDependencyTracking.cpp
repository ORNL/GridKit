/**
 * @file WsccDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WSCC load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WsccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Wscc<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Wscc<DependencyTracking::Variable, long int>;
    template class Wscc<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Wscc, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
