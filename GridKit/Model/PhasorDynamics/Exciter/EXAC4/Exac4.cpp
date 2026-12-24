/**
 * @file Exac4.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXAC4 exciter model.
 */

#include "Exac4Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac4<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exac4: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exac4<double, long int>;
      template class Exac4<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
