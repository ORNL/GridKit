/**
 * @file Pv1eDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the PV1E electrical control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pv1eImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Pv1e<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Pv1e<DependencyTracking::Variable, long int>;
      template class Pv1e<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Pv1e, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
