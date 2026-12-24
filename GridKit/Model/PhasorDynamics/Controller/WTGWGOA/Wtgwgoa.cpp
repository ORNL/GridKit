/**
 * @file Wtgwgoa.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WTGWGOA controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WtgwgoaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wtgwgoa<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wtgwgoa: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wtgwgoa<double, long int>;
      template class Wtgwgoa<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Wtgwgoa, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
