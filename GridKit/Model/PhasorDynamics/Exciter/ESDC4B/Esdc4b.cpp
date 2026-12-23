/**
 * @file Esdc4b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESDC4B exciter model.
 */

#include "Esdc4bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esdc4b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esdc4b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esdc4b<double, long int>;
      template class Esdc4b<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
