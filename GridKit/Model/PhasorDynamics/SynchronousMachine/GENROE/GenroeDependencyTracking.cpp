/**
 * @file GenroeDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENROE machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenroeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Genroe<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Genroe<DependencyTracking::Variable, long int>;
    template class Genroe<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Genroe, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
