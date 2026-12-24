/**
 * @file Vhvdc1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the VHVDC1 VSC DC line model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Vhvdc1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Vhvdc1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Vhvdc1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Vhvdc1<double, long int>;
      template class Vhvdc1<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Vhvdc1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
