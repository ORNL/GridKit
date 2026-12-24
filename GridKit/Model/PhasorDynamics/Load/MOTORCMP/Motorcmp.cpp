/**
 * @file Motorcmp.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the MOTORCMP load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "MotorcmpImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Motorcmp<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Motorcmp: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Motorcmp<double, long int>;
    template class Motorcmp<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Motorcmp, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
