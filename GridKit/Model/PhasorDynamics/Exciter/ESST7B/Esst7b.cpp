/**
 * @file Esst7b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESST7B exciter model.
 */

#include "Esst7bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esst7b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esst7b<double, long int>;
      template class Esst7b<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
