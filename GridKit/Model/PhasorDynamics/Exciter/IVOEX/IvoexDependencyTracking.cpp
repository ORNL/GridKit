/**
 * @file IvoexDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the IVOEX exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "IvoexImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ivoex<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Ivoex<DependencyTracking::Variable, long int>;
      template class Ivoex<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Ivoex, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
