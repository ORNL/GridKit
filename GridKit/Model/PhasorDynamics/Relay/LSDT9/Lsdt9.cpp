/**
 * @file Lsdt9.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the LSDT9 relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Lsdt9Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Lsdt9<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Lsdt9: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Lsdt9<double, long int>;
      template class Lsdt9<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Lsdt9, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
