/**
 * @file Exst1ptiDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXST1PTI exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exst1ptiImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exst1pti<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Exst1pti<DependencyTracking::Variable, long int>;
      template class Exst1pti<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Exst1pti, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
