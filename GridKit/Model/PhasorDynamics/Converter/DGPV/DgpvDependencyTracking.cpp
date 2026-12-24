/**
 * @file DgpvDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the DGPV converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "DgpvImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Dgpv<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Dgpv<DependencyTracking::Variable, long int>;
      template class Dgpv<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Dgpv, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
