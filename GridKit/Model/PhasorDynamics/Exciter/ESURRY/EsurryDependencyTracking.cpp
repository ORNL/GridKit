/**
 * @file EsurryDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the ESURRY exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "EsurryImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esurry<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Esurry<DependencyTracking::Variable, long int>;
      template class Esurry<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Esurry, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
