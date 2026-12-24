/**
 * @file HygovrDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the HYGOVR governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "HygovrImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Hygovr<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Hygovr<DependencyTracking::Variable, long int>;
      template class Hygovr<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Hygovr, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
