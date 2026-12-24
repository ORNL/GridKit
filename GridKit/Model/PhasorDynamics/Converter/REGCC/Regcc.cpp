/**
 * @file Regcc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REGCC converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RegccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Regcc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Regcc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Regcc<double, long int>;
      template class Regcc<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Regcc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
