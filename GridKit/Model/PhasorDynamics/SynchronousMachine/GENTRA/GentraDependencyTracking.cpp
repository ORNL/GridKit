/**
 * @file GentraDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENTRA machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GentraImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gentra<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Gentra<DependencyTracking::Variable, long int>;
    template class Gentra<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Gentra, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
