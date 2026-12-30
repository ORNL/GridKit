/**
 * @file Epcdc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EPCDC converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "EpcdcImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Epcdc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Epcdc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Epcdc<double, long int>;
      template class Epcdc<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Epcdc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
