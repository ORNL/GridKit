/**
 * @file Maxex1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the MAXEX1 limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Maxex1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Maxex1<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Maxex1<DependencyTracking::Variable, long int>;
      template class Maxex1<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Maxex1, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
