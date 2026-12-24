/**
 * @file Wtgtrqa.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WTGTRQA torque-control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WtgtrqaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wtgtrqa: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wtgtrqa<double, long int>;
      template class Wtgtrqa<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Wtgtrqa, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
