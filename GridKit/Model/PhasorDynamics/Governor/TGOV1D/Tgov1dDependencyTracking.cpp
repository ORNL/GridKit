/**
 * @file Tgov1dDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the TGOV1D governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Tgov1dImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Tgov1d<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Tgov1d<DependencyTracking::Variable, long int>;
      template class Tgov1d<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Tgov1d, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
