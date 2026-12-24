/**
 * @file Ieeeg1pid.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEEG1PID governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ieeeg1pidImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ieeeg1pid<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieeeg1pid: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieeeg1pid<double, long int>;
      template class Ieeeg1pid<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Ieeeg1pid, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
