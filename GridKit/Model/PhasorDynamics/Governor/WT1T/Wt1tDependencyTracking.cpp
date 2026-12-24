/**
 * @file Wt1tDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WT1T drive-train model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt1tImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wt1t<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wt1t<DependencyTracking::Variable, long int>;
      template class Wt1t<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Wt1t, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
