/**
 * @file Lsdt2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the LSDT2 relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Lsdt2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Lsdt2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Lsdt2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Lsdt2<double, long int>;
      template class Lsdt2<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Lsdt2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
