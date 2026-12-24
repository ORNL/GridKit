/**
 * @file St2cutDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the ST2CUT stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St2cutImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int St2cut<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class St2cut<DependencyTracking::Variable, long int>;
      template class St2cut<DependencyTracking::Variable, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Stabilizer::St2cut, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
