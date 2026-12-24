/**
 * @file Lcfb1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LCFB1 turbine load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Lcfb1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Lcfb1<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Lcfb1<DependencyTracking::Variable, long int>;
      template class Lcfb1<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Lcfb1, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
