/**
 * @file St5c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ST5C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St5cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St5c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "St5c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class St5c<double, long int>;
      template class St5c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::St5c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
