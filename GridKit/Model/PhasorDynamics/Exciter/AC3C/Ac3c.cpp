/**
 * @file Ac3c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the AC3C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ac3cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ac3c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ac3c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ac3c<double, long int>;
      template class Ac3c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ac3c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
