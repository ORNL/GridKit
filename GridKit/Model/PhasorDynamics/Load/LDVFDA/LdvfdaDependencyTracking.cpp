/**
 * @file LdvfdaDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the LDVFDA load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LdvfdaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ldvfda<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Ldvfda<DependencyTracking::Variable, long int>;
    template class Ldvfda<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Ldvfda, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
