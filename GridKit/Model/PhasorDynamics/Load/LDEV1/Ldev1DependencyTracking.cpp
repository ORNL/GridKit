/**
 * @file Ldev1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LDEV1 load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ldev1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ldev1<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Ldev1<DependencyTracking::Variable, long int>;
    template class Ldev1<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Ldev1, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
