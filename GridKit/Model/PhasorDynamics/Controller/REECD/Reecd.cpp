/**
 * @file Reecd.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REECD electrical control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ReecdImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Reecd<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Reecd: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Reecd<double, long int>;
      template class Reecd<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Reecd, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
