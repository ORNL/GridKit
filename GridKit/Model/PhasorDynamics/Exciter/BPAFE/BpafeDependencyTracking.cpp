/**
 * @file BpafeDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the BPAFE exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpafeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpafe<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Bpafe<DependencyTracking::Variable, long int>;
      template class Bpafe<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Bpafe, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
