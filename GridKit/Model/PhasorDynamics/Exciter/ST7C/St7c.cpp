/**
 * @file St7c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ST7C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St7cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St7c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "St7c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class St7c<double, long int>;
      template class St7c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::St7c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
