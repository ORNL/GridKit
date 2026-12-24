/**
 * @file Cimtr2DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CIMTR2 motor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cimtr2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cimtr2<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Cimtr2<DependencyTracking::Variable, long int>;
    template class Cimtr2<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Cimtr2, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
