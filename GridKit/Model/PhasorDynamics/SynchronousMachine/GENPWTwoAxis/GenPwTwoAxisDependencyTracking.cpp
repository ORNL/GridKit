/**
 * @file GenPwTwoAxisDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENPWTwoAxis machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenPwTwoAxisImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int GenPwTwoAxis<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class GenPwTwoAxis<DependencyTracking::Variable, long int>;
    template class GenPwTwoAxis<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<GenPwTwoAxis, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
