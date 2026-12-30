/**
 * @file DistrelayDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the DISTRELAY relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "DistrelayImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Distrelay<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Distrelay<DependencyTracking::Variable, long int>;
      template class Distrelay<DependencyTracking::Variable, size_t>;
    } // namespace Relay

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Relay::Distrelay, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
