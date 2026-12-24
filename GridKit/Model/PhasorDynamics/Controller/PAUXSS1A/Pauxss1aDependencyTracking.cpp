/**
 * @file Pauxss1aDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the PAUXSS1A auxiliary power controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pauxss1aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Pauxss1a<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Pauxss1a<DependencyTracking::Variable, long int>;
      template class Pauxss1a<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Pauxss1a, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
