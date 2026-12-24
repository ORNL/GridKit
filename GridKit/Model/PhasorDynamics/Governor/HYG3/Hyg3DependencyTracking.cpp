/**
 * @file Hyg3DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the HYG3 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Hyg3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Hyg3<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Hyg3<DependencyTracking::Variable, long int>;
      template class Hyg3<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Hyg3, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
