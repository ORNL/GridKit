/**
 * @file Var2DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the VAR2 var controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Var2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Var2<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Var2<DependencyTracking::Variable, long int>;
      template class Var2<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Var2, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
