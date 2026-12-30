/**
 * @file Cdc6DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CDC6 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cdc6Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Cdc6<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Cdc6<DependencyTracking::Variable, long int>;
      template class Cdc6<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Cdc6, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
