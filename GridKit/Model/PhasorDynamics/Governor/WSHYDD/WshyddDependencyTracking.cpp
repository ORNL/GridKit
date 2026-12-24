/**
 * @file WshyddDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WSHYDD governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WshyddImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wshydd<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wshydd<DependencyTracking::Variable, long int>;
      template class Wshydd<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Wshydd, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
