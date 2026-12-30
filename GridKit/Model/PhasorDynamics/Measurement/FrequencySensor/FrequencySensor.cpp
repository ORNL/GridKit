/**
 * @file FrequencySensor.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the frequency sensor.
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
        Log::misc() << "FrequencySensor: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class FrequencySensor<double, long int>;
      template class FrequencySensor<double, size_t>;
    } // namespace Measurement

    template DeviceEntry<double, size_t> deviceEntry<Measurement::FrequencySensor, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
