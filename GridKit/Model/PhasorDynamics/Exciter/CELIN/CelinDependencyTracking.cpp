/**
 * @file CelinDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CELIN exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CelinImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Celin<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Celin<DependencyTracking::Variable, long int>;
      template class Celin<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Celin, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
