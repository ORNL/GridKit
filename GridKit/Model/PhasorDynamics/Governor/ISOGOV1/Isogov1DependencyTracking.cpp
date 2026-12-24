/**
 * @file Isogov1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the ISOGOV1 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Isogov1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Isogov1<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Isogov1<DependencyTracking::Variable, long int>;
      template class Isogov1<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Isogov1, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
