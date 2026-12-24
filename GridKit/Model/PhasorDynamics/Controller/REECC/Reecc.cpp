/**
 * @file Reecc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REECC electrical control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ReeccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Reecc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Reecc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Reecc<double, long int>;
      template class Reecc<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Reecc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
