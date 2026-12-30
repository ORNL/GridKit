/**
 * @file ScmovDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the SCMOV branch model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ScmovImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Scmov<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Scmov<DependencyTracking::Variable, long int>;
    template class Scmov<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Scmov, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
