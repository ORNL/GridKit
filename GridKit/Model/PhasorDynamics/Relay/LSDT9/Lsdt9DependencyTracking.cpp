/**
 * @file Lsdt9DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LSDT9 relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Lsdt9Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Lsdt9<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Lsdt9<DependencyTracking::Variable, long int>;
      template class Lsdt9<DependencyTracking::Variable, size_t>;
    } // namespace Relay

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Relay::Lsdt9, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
