/**
 * @file GenPwFluxDecayDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENPWFluxDecay machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenPwFluxDecayImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int GenPwFluxDecay<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class GenPwFluxDecay<DependencyTracking::Variable, long int>;
    template class GenPwFluxDecay<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<GenPwFluxDecay, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
