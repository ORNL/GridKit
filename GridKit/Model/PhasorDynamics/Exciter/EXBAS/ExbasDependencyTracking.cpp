/**
 * @file ExbasDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXBAS exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ExbasImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exbas<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Exbas<DependencyTracking::Variable, long int>;
      template class Exbas<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Exbas, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
