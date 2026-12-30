/**
 * @file Tiocrs.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the TIOCRS relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "TiocrsImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Tiocrs<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Tiocrs: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Tiocrs<double, long int>;
      template class Tiocrs<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Tiocrs, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
