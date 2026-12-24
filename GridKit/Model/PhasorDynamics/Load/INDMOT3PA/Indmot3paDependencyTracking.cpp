/**
 * @file Indmot3paDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the INDMOT3PA load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Indmot3paImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Indmot3pa<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Indmot3pa<DependencyTracking::Variable, long int>;
    template class Indmot3pa<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Indmot3pa, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
