/**
 * @file Exwtg1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXWTG1 rotor-resistance control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exwtg1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Exwtg1<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Exwtg1<DependencyTracking::Variable, long int>;
      template class Exwtg1<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Exwtg1, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
