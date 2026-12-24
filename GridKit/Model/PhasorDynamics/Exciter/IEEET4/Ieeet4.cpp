/**
 * @file Ieeet4.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEET4 exciter model.
 */

#include "Ieeet4Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ieeet4<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieeet4: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieeet4<double, long int>;
      template class Ieeet4<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
