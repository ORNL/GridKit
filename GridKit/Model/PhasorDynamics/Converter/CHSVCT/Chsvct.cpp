/**
 * @file Chsvct.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CHSVCT converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ChsvctImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Chsvct<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Chsvct: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Chsvct<double, long int>;
      template class Chsvct<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Chsvct, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
