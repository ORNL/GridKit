/**
 * @file St6c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ST6C exciter model.
 */

#include "St6cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int St6c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "St6c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class St6c<double, long int>;
      template class St6c<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
