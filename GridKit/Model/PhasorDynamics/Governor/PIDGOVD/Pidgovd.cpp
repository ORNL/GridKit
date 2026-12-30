/**
 * @file Pidgovd.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PIDGOVD governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "PidgovdImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Pidgovd<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pidgovd: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pidgovd<double, long int>;
      template class Pidgovd<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Pidgovd, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
