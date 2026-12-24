/**
 * @file Tgov3DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the TGOV3 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Tgov3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Tgov3<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Tgov3<DependencyTracking::Variable, long int>;
      template class Tgov3<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Tgov3, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
