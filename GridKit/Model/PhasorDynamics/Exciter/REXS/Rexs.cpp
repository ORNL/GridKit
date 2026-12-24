/**
 * @file Rexs.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REXS exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RexsImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Rexs<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Rexs: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Rexs<double, long int>;
      template class Rexs<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Rexs, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
