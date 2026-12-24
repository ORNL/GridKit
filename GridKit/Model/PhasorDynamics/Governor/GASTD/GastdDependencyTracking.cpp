/**
 * @file GastdDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GASTD governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GastdImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gastd<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Gastd<DependencyTracking::Variable, long int>;
      template class Gastd<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Gastd, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
