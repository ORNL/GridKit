/**
 * @file BpaejDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the BPAEJ exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpaejImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpaej<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Bpaej<DependencyTracking::Variable, long int>;
      template class Bpaej<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Bpaej, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
