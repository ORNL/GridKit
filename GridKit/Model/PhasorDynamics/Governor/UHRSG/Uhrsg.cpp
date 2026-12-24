/**
 * @file Uhrsg.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the UHRSG governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "UhrsgImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Uhrsg<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Uhrsg: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Uhrsg<double, long int>;
      template class Uhrsg<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Uhrsg, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
