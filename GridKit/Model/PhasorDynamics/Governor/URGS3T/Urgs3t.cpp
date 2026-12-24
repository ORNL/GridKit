/**
 * @file Urgs3t.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the URGS3T governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Urgs3tImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Urgs3t<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Urgs3t: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Urgs3t<double, long int>;
      template class Urgs3t<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Urgs3t, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
