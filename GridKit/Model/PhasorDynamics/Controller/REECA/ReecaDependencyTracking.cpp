/**
 * @file ReecaDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the REECA electrical control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ReecaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Reeca<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Reeca<DependencyTracking::Variable, long int>;
      template class Reeca<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Reeca, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
