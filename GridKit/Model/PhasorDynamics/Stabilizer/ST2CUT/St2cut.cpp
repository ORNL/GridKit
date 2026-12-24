/**
 * @file St2cut.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ST2CUT stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St2cutImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int St2cut<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "St2cut: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class St2cut<double, long int>;
      template class St2cut<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::St2cut, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
