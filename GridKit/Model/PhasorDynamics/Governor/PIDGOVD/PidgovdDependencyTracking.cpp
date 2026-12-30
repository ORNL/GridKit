/**
 * @file PidgovdDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the PIDGOVD governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "PidgovdImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Pidgovd<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Pidgovd<DependencyTracking::Variable, long int>;
      template class Pidgovd<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Pidgovd, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
