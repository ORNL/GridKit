/**
 * @file Bpaed.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAED exciter model.
 */

#include "BpaedImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpaed<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpaed: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpaed<double, long int>;
      template class Bpaed<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
