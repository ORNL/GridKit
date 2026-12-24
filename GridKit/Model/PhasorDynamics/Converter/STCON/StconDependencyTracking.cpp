/**
 * @file StconDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the STCON converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "StconImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Stcon<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Stcon<DependencyTracking::Variable, long int>;
      template class Stcon<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Stcon, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
