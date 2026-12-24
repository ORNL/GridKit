/**
 * @file Oel5c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the OEL5C limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Oel5cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Oel5c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Oel5c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Oel5c<double, long int>;
      template class Oel5c<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Oel5c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
