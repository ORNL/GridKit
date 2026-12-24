/**
 * @file Iee2stDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the IEE2ST stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Iee2stImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Iee2st<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Iee2st<DependencyTracking::Variable, long int>;
      template class Iee2st<DependencyTracking::Variable, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Stabilizer::Iee2st, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
