/**
 * @file St8c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ST8C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St8cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St8c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "St8c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class St8c<double, long int>;
      template class St8c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::St8c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
