/**
 * @file FrequencySensorDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the frequency sensor.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "FrequencySensorImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Measurement
    {
      template <typename scalar_type, typename index_type>
      int FrequencySensor<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class FrequencySensor<DependencyTracking::Variable, long int>;
      template class FrequencySensor<DependencyTracking::Variable, size_t>;
    } // namespace Measurement

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Measurement::FrequencySensor, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
