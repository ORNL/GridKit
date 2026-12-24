/**
 * @file Emac1t.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EMAC1T exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Emac1tImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Emac1t<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Emac1t: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Emac1t<double, long int>;
      template class Emac1t<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Emac1t, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
