/**
 * @file Gast2aairDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GAST2AAIR governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Gast2aairImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gast2aair<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Gast2aair<DependencyTracking::Variable, long int>;
      template class Gast2aair<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Gast2aair, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
