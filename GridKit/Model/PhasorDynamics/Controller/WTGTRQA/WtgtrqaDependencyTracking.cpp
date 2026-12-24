/**
 * @file WtgtrqaDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WTGTRQA torque-control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WtgtrqaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wtgtrqa<DependencyTracking::Variable, long int>;
      template class Wtgtrqa<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Wtgtrqa, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
