/**
 * @file Locti.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the LOCTI relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LoctiImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Locti<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Locti: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Locti<double, long int>;
      template class Locti<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Locti, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
