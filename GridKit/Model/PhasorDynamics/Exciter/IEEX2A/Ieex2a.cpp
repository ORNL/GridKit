/**
 * @file Ieex2a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEX2A exciter model.
 */

#include "Ieex2aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ieex2a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieex2a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieex2a<double, long int>;
      template class Ieex2a<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
