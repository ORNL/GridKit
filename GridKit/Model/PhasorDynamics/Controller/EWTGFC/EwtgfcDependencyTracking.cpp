/**
 * @file EwtgfcDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EWTGFC electrical control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "EwtgfcImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Ewtgfc<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Ewtgfc<DependencyTracking::Variable, long int>;
      template class Ewtgfc<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Ewtgfc, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
