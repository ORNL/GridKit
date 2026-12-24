/**
 * @file GewtgDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GEWTG converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GewtgImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Gewtg<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Gewtg<DependencyTracking::Variable, long int>;
      template class Gewtg<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Gewtg, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
