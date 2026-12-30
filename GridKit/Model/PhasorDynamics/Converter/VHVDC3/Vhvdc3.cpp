/**
 * @file Vhvdc3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the VHVDC3 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Vhvdc3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Vhvdc3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Vhvdc3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Vhvdc3<double, long int>;
      template class Vhvdc3<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Vhvdc3, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
