/**
 * @file IeesgoDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the IEESGO governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "IeesgoImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ieesgo<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Ieesgo<DependencyTracking::Variable, long int>;
      template class Ieesgo<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Ieesgo, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
