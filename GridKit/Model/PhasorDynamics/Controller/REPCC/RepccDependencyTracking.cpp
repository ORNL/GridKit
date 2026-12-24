/**
 * @file RepccDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the REPCC plant control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RepccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Repcc<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Repcc<DependencyTracking::Variable, long int>;
      template class Repcc<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Repcc, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
