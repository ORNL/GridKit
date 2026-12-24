/**
 * @file W2301DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the W2301 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "W2301Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int W2301<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class W2301<DependencyTracking::Variable, long int>;
      template class W2301<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::W2301, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
