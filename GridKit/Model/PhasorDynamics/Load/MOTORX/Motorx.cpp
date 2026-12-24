/**
 * @file Motorx.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the MOTORX load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "MotorxImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Motorx<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Motorx: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Motorx<double, long int>;
    template class Motorx<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Motorx, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
