/**
 * @file HygovdDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the HYGOVD governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "HygovdImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Hygovd<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Hygovd<DependencyTracking::Variable, long int>;
      template class Hygovd<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Hygovd, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
