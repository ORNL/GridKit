/**
 * @file Lsdt1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the LSDT1 relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Lsdt1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Lsdt1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Lsdt1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Lsdt1<double, long int>;
      template class Lsdt1<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Lsdt1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
