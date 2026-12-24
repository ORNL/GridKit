/**
 * @file Ewtgfc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EWTGFC electrical control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "EwtgfcImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Ewtgfc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ewtgfc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ewtgfc<double, long int>;
      template class Ewtgfc<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Ewtgfc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
