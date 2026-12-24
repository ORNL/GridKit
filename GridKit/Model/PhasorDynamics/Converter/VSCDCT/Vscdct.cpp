/**
 * @file Vscdct.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the VSCDCT VSC DC line model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "VscdctImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Vscdct: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Vscdct<double, long int>;
      template class Vscdct<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Vscdct, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
