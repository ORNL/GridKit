/**
 * @file Bpafc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAFC exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpafcImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpafc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpafc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpafc<double, long int>;
      template class Bpafc<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpafc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
