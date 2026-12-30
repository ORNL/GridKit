/**
 * @file Lsdt2DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LSDT2 relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Lsdt2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Lsdt2<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Lsdt2<DependencyTracking::Variable, long int>;
      template class Lsdt2<DependencyTracking::Variable, size_t>;
    } // namespace Relay

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Relay::Lsdt2, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
