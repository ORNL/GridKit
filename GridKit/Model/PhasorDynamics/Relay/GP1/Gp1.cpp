/**
 * @file Gp1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GP1 relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Gp1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Gp1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Gp1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Gp1<double, long int>;
      template class Gp1<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Gp1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
