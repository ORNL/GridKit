/**
 * @file Wtgpta.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WTGPTA pitch-control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WtgptaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wtgpta<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wtgpta: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wtgpta<double, long int>;
      template class Wtgpta<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Wtgpta, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
