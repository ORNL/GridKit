/**
 * @file ChsvctDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CHSVCT converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ChsvctImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Chsvct<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Chsvct<DependencyTracking::Variable, long int>;
      template class Chsvct<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Chsvct, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
