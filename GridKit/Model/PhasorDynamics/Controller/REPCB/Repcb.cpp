/**
 * @file Repcb.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REPCB plant control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RepcbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Repcb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Repcb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Repcb<double, long int>;
      template class Repcb<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Repcb, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
