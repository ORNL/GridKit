/**
 * @file Pv1e.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PV1E electrical control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pv1eImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Pv1e<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pv1e: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pv1e<double, long int>;
      template class Pv1e<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Pv1e, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
