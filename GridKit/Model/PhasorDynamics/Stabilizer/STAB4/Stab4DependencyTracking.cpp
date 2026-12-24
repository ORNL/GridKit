/**
 * @file Stab4DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the STAB4 stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Stab4Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Stab4<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Stab4<DependencyTracking::Variable, long int>;
      template class Stab4<DependencyTracking::Variable, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Stabilizer::Stab4, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
