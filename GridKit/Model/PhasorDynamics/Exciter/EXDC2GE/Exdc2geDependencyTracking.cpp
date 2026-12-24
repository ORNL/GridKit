/**
 * @file Exdc2geDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXDC2GE exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exdc2geImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exdc2ge<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Exdc2ge<DependencyTracking::Variable, long int>;
      template class Exdc2ge<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Exdc2ge, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
