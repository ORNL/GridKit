/**
 * @file ReeccDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the REECC electrical control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ReeccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Reecc<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Reecc<DependencyTracking::Variable, long int>;
      template class Reecc<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Reecc, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
