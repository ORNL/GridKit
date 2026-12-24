/**
 * @file Mnlex3DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the MNLEX3 limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Mnlex3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Mnlex3<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Mnlex3<DependencyTracking::Variable, long int>;
      template class Mnlex3<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Mnlex3, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
