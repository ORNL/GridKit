/**
 * @file Motorc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the MOTORC load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "MotorcImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Motorc<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Motorc: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Motorc<double, long int>;
    template class Motorc<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Motorc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
