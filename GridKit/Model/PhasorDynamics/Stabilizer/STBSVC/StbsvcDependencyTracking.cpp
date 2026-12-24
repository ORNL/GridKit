/**
 * @file StbsvcDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the STBSVC stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "StbsvcImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Stbsvc<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Stbsvc<DependencyTracking::Variable, long int>;
      template class Stbsvc<DependencyTracking::Variable, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Stabilizer::Stbsvc, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
