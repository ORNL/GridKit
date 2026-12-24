/**
 * @file St3c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ST3C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St3cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St3c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "St3c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class St3c<double, long int>;
      template class St3c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::St3c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
