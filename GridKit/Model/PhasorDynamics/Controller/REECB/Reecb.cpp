/**
 * @file Reecb.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REECB electrical-control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ReecbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /**
       * @brief Report that a separate Jacobian is unavailable in the plain-real build.
       */
      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Reecb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Reecb<double, long int>;
      template class Reecb<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Reecb, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
