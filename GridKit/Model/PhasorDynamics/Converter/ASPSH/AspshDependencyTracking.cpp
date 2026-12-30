/**
 * @file AspshDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the ASPSH converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "AspshImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Aspsh<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Aspsh<DependencyTracking::Variable, long int>;
      template class Aspsh<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Aspsh, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
