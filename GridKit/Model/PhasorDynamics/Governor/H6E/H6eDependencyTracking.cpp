/**
 * @file H6eDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the H6E governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "H6eImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int H6e<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class H6e<DependencyTracking::Variable, long int>;
      template class H6e<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::H6e, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
