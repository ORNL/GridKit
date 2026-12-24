/**
 * @file HrsgsimpleDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the HRSGSimple governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "HrsgsimpleImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Hrsgsimple<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Hrsgsimple<DependencyTracking::Variable, long int>;
      template class Hrsgsimple<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Hrsgsimple, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
