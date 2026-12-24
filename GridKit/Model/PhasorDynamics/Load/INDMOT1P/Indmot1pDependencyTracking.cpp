/**
 * @file Indmot1pDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the INDMOT1P load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Indmot1pImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Indmot1p<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Indmot1p<DependencyTracking::Variable, long int>;
    template class Indmot1p<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Indmot1p, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
