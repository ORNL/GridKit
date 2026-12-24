/**
 * @file Esst5bDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the ESST5B exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esst5bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esst5b<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Esst5b<DependencyTracking::Variable, long int>;
      template class Esst5b<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Esst5b, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
