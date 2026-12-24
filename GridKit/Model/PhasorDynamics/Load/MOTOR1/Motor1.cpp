/**
 * @file Motor1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the MOTOR1 motor model.
 */

#include "Motor1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Motor1<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Motor1: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Motor1<double, long int>;
    template class Motor1<double, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
