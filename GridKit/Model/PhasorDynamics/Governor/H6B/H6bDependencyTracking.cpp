/**
 * @file H6bDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the H6B governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "H6bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int H6b<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class H6b<DependencyTracking::Variable, long int>;
      template class H6b<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::H6b, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
