/**
 * @file RegcbDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the REGCB converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RegcbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Regcb<DependencyTracking::Variable, long int>;
      template class Regcb<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Regcb, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
