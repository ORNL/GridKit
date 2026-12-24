/**
 * @file St6cpti.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ST6CPTI exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "St6cptiImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St6cpti<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "St6cpti: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class St6cpti<double, long int>;
      template class St6cpti<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::St6cpti, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
