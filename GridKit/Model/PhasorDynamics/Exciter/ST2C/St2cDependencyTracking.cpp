/**
 * @file St2cDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the ST2C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St2cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St2c<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class St2c<DependencyTracking::Variable, long int>;
      template class St2c<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::St2c, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
