/**
 * @file EpcdcDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EPCDC converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "EpcdcImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Epcdc<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Epcdc<DependencyTracking::Variable, long int>;
      template class Epcdc<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Epcdc, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
