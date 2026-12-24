/**
 * @file St4c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ST4C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St4cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St4c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "St4c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class St4c<double, long int>;
      template class St4c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::St4c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
