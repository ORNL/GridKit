/**
 * @file Ex2000.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EX2000 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ex2000Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ex2000: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ex2000<double, long int>;
      template class Ex2000<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ex2000, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
