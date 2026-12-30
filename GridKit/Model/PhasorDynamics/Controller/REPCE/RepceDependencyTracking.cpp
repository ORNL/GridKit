/**
 * @file RepceDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the REPCE controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RepceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Repce<DependencyTracking::Variable, long int>;
      template class Repce<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Repce, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
