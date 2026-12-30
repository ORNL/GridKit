/**
 * @file Gp2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GP2 relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Gp2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Gp2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Gp2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Gp2<double, long int>;
      template class Gp2<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Gp2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
