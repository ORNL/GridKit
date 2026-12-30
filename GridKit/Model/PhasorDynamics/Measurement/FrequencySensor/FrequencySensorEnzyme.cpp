/**
 * @file FrequencySensorEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the frequency sensor.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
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
        return this->evaluateSparseJacobian(*this);
      }

      template class FrequencySensor<double, long int>;
      template class FrequencySensor<double, size_t>;
    } // namespace Measurement

    template DeviceEntry<double, size_t> deviceEntry<Measurement::FrequencySensor, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
