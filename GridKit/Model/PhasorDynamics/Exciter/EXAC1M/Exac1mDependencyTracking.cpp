/**
 * @file Exac1mDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXAC1M exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exac1mImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac1m<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Exac1m<DependencyTracking::Variable, long int>;
      template class Exac1m<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Exac1m, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
