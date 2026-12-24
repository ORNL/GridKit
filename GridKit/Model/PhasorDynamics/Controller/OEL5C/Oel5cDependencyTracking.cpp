/**
 * @file Oel5cDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the OEL5C limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Oel5cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Oel5c<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Oel5c<DependencyTracking::Variable, long int>;
      template class Oel5c<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Oel5c, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
