/**
 * @file Pv1gDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the PV1G converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pv1gImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Pv1g<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Pv1g<DependencyTracking::Variable, long int>;
      template class Pv1g<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Pv1g, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
