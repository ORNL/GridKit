/**
 * @file LhvrtDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LHVRT relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LhvrtImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Lhvrt<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Lhvrt<DependencyTracking::Variable, long int>;
      template class Lhvrt<DependencyTracking::Variable, size_t>;
    } // namespace Relay

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Relay::Lhvrt, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
