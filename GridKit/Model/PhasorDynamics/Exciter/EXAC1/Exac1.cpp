/**
 * @file Exac1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXAC1 exciter model.
 */

#include "Exac1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exac1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exac1<double, long int>;
      template class Exac1<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
