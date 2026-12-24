/**
 * @file Pss4bDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the PSS4B stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pss4bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss4b<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Pss4b<DependencyTracking::Variable, long int>;
      template class Pss4b<DependencyTracking::Variable, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Stabilizer::Pss4b, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
