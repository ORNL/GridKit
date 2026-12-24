/**
 * @file Exdc4DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXDC4 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exdc4Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exdc4<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Exdc4<DependencyTracking::Variable, long int>;
      template class Exdc4<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Exdc4, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
