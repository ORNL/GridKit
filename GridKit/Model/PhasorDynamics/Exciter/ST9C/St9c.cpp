/**
 * @file St9c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ST9C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St9cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St9c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "St9c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class St9c<double, long int>;
      template class St9c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::St9c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
