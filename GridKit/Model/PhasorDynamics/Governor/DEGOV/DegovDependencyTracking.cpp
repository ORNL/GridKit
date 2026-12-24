/**
 * @file DegovDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the DEGOV governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "DegovImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Degov<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Degov<DependencyTracking::Variable, long int>;
      template class Degov<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Degov, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
