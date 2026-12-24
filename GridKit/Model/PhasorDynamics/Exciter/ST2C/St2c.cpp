/**
 * @file St2c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ST2C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St2cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St2c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "St2c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class St2c<double, long int>;
      template class St2c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::St2c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
