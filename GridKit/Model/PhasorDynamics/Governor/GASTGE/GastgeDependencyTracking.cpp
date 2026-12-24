/**
 * @file GastgeDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GASTGE governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GastgeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gastge<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Gastge<DependencyTracking::Variable, long int>;
      template class Gastge<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Gastge, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
