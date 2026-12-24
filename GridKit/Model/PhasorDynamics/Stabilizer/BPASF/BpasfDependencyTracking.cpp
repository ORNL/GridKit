/**
 * @file BpasfDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the BPASF stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpasfImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Bpasf<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Bpasf<DependencyTracking::Variable, long int>;
      template class Bpasf<DependencyTracking::Variable, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Stabilizer::Bpasf, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
