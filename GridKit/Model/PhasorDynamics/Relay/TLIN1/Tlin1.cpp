/**
 * @file Tlin1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the TLIN1 relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Tlin1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Tlin1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Tlin1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Tlin1<double, long int>;
      template class Tlin1<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Tlin1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
