/**
 * @file Esdc4bDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the ESDC4B exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esdc4bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esdc4b<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Esdc4b<DependencyTracking::Variable, long int>;
      template class Esdc4b<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Esdc4b, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
