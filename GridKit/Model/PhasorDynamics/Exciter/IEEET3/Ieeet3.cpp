/**
 * @file Ieeet3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEET3 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ieeet3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ieeet3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieeet3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieeet3<double, long int>;
      template class Ieeet3<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ieeet3, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
