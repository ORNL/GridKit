/**
 * @file GenwriDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENWRI induction generator model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenwriImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Genwri<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Genwri<DependencyTracking::Variable, long int>;
      template class Genwri<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Genwri, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
