/**
 * @file St10c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ST10C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St10cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St10c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "St10c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class St10c<double, long int>;
      template class St10c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::St10c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
