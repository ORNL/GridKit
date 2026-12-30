/**
 * @file WtgibffraDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WTGIBFFRA controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WtgibffraImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wtgibffra<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wtgibffra<DependencyTracking::Variable, long int>;
      template class Wtgibffra<DependencyTracking::Variable, size_t>;
    } // namespace Controller

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Controller::Wtgibffra, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
