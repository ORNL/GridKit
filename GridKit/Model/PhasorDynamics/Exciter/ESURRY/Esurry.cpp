/**
 * @file Esurry.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESURRY exciter model.
 */

#include "EsurryImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esurry<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esurry: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esurry<double, long int>;
      template class Esurry<double, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
