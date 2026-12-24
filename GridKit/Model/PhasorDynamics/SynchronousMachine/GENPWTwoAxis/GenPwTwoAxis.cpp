/**
 * @file GenPwTwoAxis.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GENPWTwoAxis machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenPwTwoAxisImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int GenPwTwoAxis<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "GenPwTwoAxis: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class GenPwTwoAxis<double, long int>;
    template class GenPwTwoAxis<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<GenPwTwoAxis, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
