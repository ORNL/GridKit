/**
 * @file Wtgptb.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WTGPTB pitch-control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WtgptbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wtgptb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wtgptb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wtgptb<double, long int>;
      template class Wtgptb<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Wtgptb, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
