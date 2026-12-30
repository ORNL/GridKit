/**
 * @file Distrelay.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the DISTRELAY relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "DistrelayImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Distrelay<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Distrelay: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Distrelay<double, long int>;
      template class Distrelay<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Distrelay, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
