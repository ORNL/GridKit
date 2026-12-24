/**
 * @file Lcfb1ptiDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LCFB1PTI turbine load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Lcfb1ptiImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Lcfb1pti<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Lcfb1pti<DependencyTracking::Variable, long int>;
      template class Lcfb1pti<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Lcfb1pti, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
