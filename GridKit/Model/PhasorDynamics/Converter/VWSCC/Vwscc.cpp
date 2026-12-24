/**
 * @file Vwscc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the VWSCC converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "VwsccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Vwscc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Vwscc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Vwscc<double, long int>;
      template class Vwscc<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Vwscc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
