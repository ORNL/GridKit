/**
 * @file UccpssDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the UCCPSS governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "UccpssImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Uccpss<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Uccpss<DependencyTracking::Variable, long int>;
      template class Uccpss<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Uccpss, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
