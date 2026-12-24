/**
 * @file VscdctDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the VSCDCT VSC DC line model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "VscdctImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Vscdct<DependencyTracking::Variable, long int>;
      template class Vscdct<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Vscdct, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
