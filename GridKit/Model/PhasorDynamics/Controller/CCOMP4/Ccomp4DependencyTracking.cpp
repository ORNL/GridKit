/**
 * @file Ccomp4DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CCOMP4 controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ccomp4Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Ccomp4<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Ccomp4<DependencyTracking::Variable, long int>;
      template class Ccomp4<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Ccomp4, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
