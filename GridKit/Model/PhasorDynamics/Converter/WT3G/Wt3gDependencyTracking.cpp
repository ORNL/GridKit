/**
 * @file Wt3gDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WT3G converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt3gImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Wt3g<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wt3g<DependencyTracking::Variable, long int>;
      template class Wt3g<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Wt3g, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
