/**
 * @file WshygpDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WSHYGP governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WshygpImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wshygp<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wshygp<DependencyTracking::Variable, long int>;
      template class Wshygp<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Wshygp, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
