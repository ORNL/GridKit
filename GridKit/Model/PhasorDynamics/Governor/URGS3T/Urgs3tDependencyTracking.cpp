/**
 * @file Urgs3tDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the URGS3T governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Urgs3tImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Urgs3t<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Urgs3t<DependencyTracking::Variable, long int>;
      template class Urgs3t<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Urgs3t, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
