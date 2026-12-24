/**
 * @file Reece.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REECE electrical control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ReeceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Reece: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Reece<double, long int>;
      template class Reece<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Reece, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
