/**
 * @file WtgptaDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WTGPTA pitch-control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WtgptaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wtgpta<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wtgpta<DependencyTracking::Variable, long int>;
      template class Wtgpta<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Wtgpta, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
