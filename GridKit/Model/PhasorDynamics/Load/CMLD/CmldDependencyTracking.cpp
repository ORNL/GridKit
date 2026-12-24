/**
 * @file CmldDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CMLD load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CmldImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cmld<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Cmld<DependencyTracking::Variable, long int>;
    template class Cmld<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Cmld, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
