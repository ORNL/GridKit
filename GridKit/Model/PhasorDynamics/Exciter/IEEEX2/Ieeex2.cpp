/**
 * @file Ieeex2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEEX2 exciter model.
 */

#include "Ieeex2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ieeex2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieeex2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieeex2<double, long int>;
      template class Ieeex2<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
