/**
 * @file WtgaraDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WTGARA aerodynamic model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WtgaraImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wtgara<DependencyTracking::Variable, long int>;
      template class Wtgara<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Wtgara, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
