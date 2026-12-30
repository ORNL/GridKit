/**
 * @file Lhfrt.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the LHFRT relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LhfrtImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Lhfrt<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Lhfrt: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Lhfrt<double, long int>;
      template class Lhfrt<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Lhfrt, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
