/**
 * @file Oel2c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the OEL2C limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Oel2cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Oel2c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Oel2c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Oel2c<double, long int>;
      template class Oel2c<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Oel2c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
