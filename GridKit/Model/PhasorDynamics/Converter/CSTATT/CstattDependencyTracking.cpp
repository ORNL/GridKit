/**
 * @file CstattDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CSTATT converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CstattImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Cstatt<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Cstatt<DependencyTracking::Variable, long int>;
      template class Cstatt<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Cstatt, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
