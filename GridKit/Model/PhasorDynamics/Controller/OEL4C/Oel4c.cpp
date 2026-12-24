/**
 * @file Oel4c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the OEL4C limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Oel4cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Oel4c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Oel4c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Oel4c<double, long int>;
      template class Oel4c<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Oel4c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
