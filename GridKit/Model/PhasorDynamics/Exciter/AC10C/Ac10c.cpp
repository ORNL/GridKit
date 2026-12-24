/**
 * @file Ac10c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the AC10C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ac10cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ac10c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ac10c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ac10c<double, long int>;
      template class Ac10c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ac10c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
