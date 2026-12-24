/**
 * @file Dc1c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the DC1C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Dc1cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Dc1c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Dc1c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Dc1c<double, long int>;
      template class Dc1c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Dc1c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
