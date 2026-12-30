/**
 * @file TpshDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the TPSH governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "TpshImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Tpsh<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Tpsh<DependencyTracking::Variable, long int>;
      template class Tpsh<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Tpsh, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
