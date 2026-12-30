/**
 * @file Lhvrt.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the LHVRT relay model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LhvrtImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Lhvrt<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Lhvrt: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Lhvrt<double, long int>;
      template class Lhvrt<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Lhvrt, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
