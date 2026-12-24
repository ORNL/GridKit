/**
 * @file Rexsys.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REXSYS exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RexsysImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Rexsys<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Rexsys: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Rexsys<double, long int>;
      template class Rexsys<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Rexsys, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
