/**
 * @file OoslenDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the OOSLEN relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "OoslenImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Ooslen<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Ooslen<DependencyTracking::Variable, long int>;
      template class Ooslen<DependencyTracking::Variable, size_t>;
    } // namespace Relay

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Relay::Ooslen, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
