/**
 * @file Celin.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CELIN exciter model.
 */

#include "CelinImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Celin<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Celin: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Celin<double, long int>;
      template class Celin<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
