/**
 * @file Repcc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REPCC plant control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RepccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Repcc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Repcc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Repcc<double, long int>;
      template class Repcc<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Repcc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
