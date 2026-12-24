/**
 * @file Exdc2ptiDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXDC2PTI exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exdc2ptiImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exdc2pti<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Exdc2pti<DependencyTracking::Variable, long int>;
      template class Exdc2pti<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Exdc2pti, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
