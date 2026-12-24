/**
 * @file UhrsgDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the UHRSG governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "UhrsgImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Uhrsg<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Uhrsg<DependencyTracking::Variable, long int>;
      template class Uhrsg<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Uhrsg, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
