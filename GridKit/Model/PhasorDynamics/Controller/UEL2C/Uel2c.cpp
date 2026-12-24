/**
 * @file Uel2c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the UEL2C limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Uel2cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Uel2c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Uel2c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Uel2c<double, long int>;
      template class Uel2c<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Uel2c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
