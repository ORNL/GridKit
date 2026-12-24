/**
 * @file RepcbDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the REPCB plant control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RepcbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Repcb<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Repcb<DependencyTracking::Variable, long int>;
      template class Repcb<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Repcb, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
