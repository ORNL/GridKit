/**
 * @file Ac9cDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the AC9C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ac9cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ac9c<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Ac9c<DependencyTracking::Variable, long int>;
      template class Ac9c<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Ac9c, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
