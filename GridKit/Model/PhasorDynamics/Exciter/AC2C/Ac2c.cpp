/**
 * @file Ac2c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the AC2C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ac2cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ac2c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ac2c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ac2c<double, long int>;
      template class Ac2c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ac2c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
