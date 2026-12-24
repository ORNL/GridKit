/**
 * @file Dc2c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the DC2C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Dc2cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Dc2c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Dc2c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Dc2c<double, long int>;
      template class Dc2c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Dc2c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
