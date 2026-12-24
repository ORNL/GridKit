/**
 * @file RepcdDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the REPCD plant control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RepcdImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Repcd<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Repcd<DependencyTracking::Variable, long int>;
      template class Repcd<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Repcd, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
