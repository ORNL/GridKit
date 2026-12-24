/**
 * @file PidgovDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the PIDGOV governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "PidgovImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Pidgov<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Pidgov<DependencyTracking::Variable, long int>;
      template class Pidgov<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Pidgov, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
