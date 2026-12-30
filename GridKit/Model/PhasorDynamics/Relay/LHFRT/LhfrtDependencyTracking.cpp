/**
 * @file LhfrtDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LHFRT relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LhfrtImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Lhfrt<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Lhfrt<DependencyTracking::Variable, long int>;
      template class Lhfrt<DependencyTracking::Variable, size_t>;
    } // namespace Relay

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Relay::Lhfrt, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
