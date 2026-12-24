/**
 * @file Emac1tDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EMAC1T exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Emac1tImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Emac1t<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Emac1t<DependencyTracking::Variable, long int>;
      template class Emac1t<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Emac1t, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
