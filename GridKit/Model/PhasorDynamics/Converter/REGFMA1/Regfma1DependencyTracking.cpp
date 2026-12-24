/**
 * @file Regfma1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the REGFMA1 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Regfma1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Regfma1<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Regfma1<DependencyTracking::Variable, long int>;
      template class Regfma1<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Regfma1, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
