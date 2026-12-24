/**
 * @file Pss2cDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the PSS2C stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pss2cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss2c<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Pss2c<DependencyTracking::Variable, long int>;
      template class Pss2c<DependencyTracking::Variable, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Stabilizer::Pss2c, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
