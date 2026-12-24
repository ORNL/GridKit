/**
 * @file Exac6aDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXAC6A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exac6aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac6a<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Exac6a<DependencyTracking::Variable, long int>;
      template class Exac6a<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Exac6a, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
