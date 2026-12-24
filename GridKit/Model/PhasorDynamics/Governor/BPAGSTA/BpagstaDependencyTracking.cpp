/**
 * @file BpagstaDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the BPAGSTA governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpagstaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Bpagsta<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Bpagsta<DependencyTracking::Variable, long int>;
      template class Bpagsta<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Bpagsta, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
