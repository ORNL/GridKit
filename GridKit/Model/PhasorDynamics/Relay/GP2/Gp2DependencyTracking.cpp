/**
 * @file Gp2DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GP2 relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Gp2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Gp2<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Gp2<DependencyTracking::Variable, long int>;
      template class Gp2<DependencyTracking::Variable, size_t>;
    } // namespace Relay

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Relay::Gp2, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
