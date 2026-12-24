/**
 * @file Perc2DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the PERC2 load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Perc2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Perc2<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Perc2<DependencyTracking::Variable, long int>;
    template class Perc2<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Perc2, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
