/**
 * @file Oel3c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the OEL3C limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Oel3cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Oel3c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Oel3c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Oel3c<double, long int>;
      template class Oel3c<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Oel3c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
