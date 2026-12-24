/**
 * @file DeraDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the DERA converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "DeraImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Dera<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Dera<DependencyTracking::Variable, long int>;
      template class Dera<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Dera, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
