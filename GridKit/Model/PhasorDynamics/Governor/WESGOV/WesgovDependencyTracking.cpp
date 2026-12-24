/**
 * @file WesgovDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WESGOV governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WesgovImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wesgov<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wesgov<DependencyTracking::Variable, long int>;
      template class Wesgov<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Wesgov, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
