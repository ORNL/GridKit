/**
 * @file WndtrbDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WNDTRB governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WndtrbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wndtrb<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wndtrb<DependencyTracking::Variable, long int>;
      template class Wndtrb<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Wndtrb, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
