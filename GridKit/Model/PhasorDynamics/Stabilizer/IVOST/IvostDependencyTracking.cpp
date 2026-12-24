/**
 * @file IvostDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the IVOST stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "IvostImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Ivost<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Ivost<DependencyTracking::Variable, long int>;
      template class Ivost<DependencyTracking::Variable, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Stabilizer::Ivost, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
