/**
 * @file Exac2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXAC2 exciter model.
 */

#include "Exac2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exac2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exac2<double, long int>;
      template class Exac2<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
