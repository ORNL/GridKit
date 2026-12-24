/**
 * @file St1c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ST1C exciter model.
 */

#include "St1cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "St1c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class St1c<double, long int>;
      template class St1c<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
