/**
 * @file TiocrsDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the TIOCRS relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "TiocrsImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Tiocrs<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Tiocrs<DependencyTracking::Variable, long int>;
      template class Tiocrs<DependencyTracking::Variable, size_t>;
    } // namespace Relay

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Relay::Tiocrs, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
