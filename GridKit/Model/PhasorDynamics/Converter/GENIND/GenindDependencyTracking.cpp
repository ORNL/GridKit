/**
 * @file GenindDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENIND induction generator model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenindImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Genind<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Genind<DependencyTracking::Variable, long int>;
      template class Genind<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Genind, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
