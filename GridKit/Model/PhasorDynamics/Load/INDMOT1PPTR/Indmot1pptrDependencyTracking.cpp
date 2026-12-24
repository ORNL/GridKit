/**
 * @file Indmot1pptrDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the INDMOT1PPTR load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Indmot1pptrImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Indmot1pptr<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Indmot1pptr<DependencyTracking::Variable, long int>;
    template class Indmot1pptr<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Indmot1pptr, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
