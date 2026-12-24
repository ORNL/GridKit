/**
 * @file GpwsccDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GPWSCC governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GpwsccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gpwscc<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Gpwscc<DependencyTracking::Variable, long int>;
      template class Gpwscc<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Gpwscc, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
