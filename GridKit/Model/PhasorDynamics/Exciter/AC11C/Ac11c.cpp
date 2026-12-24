/**
 * @file Ac11c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the AC11C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ac11cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ac11c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ac11c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ac11c<double, long int>;
      template class Ac11c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ac11c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
