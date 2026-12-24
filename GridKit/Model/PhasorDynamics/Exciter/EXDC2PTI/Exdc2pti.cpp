/**
 * @file Exdc2pti.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXDC2PTI exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exdc2ptiImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exdc2pti<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exdc2pti: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exdc2pti<double, long int>;
      template class Exdc2pti<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exdc2pti, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
