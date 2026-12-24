/**
 * @file Ieeet2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEET2 exciter model.
 */

#include "Ieeet2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ieeet2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieeet2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieeet2<double, long int>;
      template class Ieeet2<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
