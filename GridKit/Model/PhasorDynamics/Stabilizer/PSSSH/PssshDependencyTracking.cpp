/**
 * @file PssshDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the PSSSH stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "PssshImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Psssh<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Psssh<DependencyTracking::Variable, long int>;
      template class Psssh<DependencyTracking::Variable, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Stabilizer::Psssh, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
