/**
 * @file Ac1c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the AC1C exciter model.
 */

#include "Ac1cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ac1c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ac1c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ac1c<double, long int>;
      template class Ac1c<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
