/**
 * @file VwsccDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the VWSCC converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "VwsccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Vwscc<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Vwscc<DependencyTracking::Variable, long int>;
      template class Vwscc<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Vwscc, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
