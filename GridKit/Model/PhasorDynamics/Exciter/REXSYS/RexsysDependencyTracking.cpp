/**
 * @file RexsysDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the REXSYS exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RexsysImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Rexsys<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Rexsys<DependencyTracking::Variable, long int>;
      template class Rexsys<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Rexsys, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
