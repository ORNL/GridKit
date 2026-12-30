/**
 * @file LoctiDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LOCTI relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LoctiImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Locti<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Locti<DependencyTracking::Variable, long int>;
      template class Locti<DependencyTracking::Variable, size_t>;
    } // namespace Relay

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Relay::Locti, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
