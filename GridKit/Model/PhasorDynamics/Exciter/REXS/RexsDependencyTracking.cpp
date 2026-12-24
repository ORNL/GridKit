/**
 * @file RexsDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the REXS exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RexsImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Rexs<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Rexs<DependencyTracking::Variable, long int>;
      template class Rexs<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Rexs, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
