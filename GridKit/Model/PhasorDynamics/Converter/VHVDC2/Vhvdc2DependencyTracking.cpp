/**
 * @file Vhvdc2DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the VHVDC2 VSC DC line model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Vhvdc2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Vhvdc2<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Vhvdc2<DependencyTracking::Variable, long int>;
      template class Vhvdc2<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Vhvdc2, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
