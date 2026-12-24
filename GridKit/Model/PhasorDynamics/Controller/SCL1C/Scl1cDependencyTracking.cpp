/**
 * @file Scl1cDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the SCL1C limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Scl1cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Scl1c<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Scl1c<DependencyTracking::Variable, long int>;
      template class Scl1c<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Scl1c, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
