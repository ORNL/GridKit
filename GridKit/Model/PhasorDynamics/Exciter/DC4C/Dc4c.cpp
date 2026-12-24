/**
 * @file Dc4c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the DC4C exciter model.
 */

#include "Dc4cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Dc4c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Dc4c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Dc4c<double, long int>;
      template class Dc4c<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
