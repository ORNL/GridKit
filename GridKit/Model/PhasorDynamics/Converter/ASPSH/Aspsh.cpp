/**
 * @file Aspsh.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ASPSH converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "AspshImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Aspsh<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Aspsh: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Aspsh<double, long int>;
      template class Aspsh<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Aspsh, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
