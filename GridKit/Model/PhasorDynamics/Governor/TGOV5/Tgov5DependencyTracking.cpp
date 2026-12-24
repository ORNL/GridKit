/**
 * @file Tgov5DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the TGOV5 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Tgov5Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Tgov5<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Tgov5<DependencyTracking::Variable, long int>;
      template class Tgov5<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Tgov5, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
