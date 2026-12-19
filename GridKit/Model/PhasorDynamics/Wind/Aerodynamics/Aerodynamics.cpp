/**
 * @file Aerodynamics.cpp
 * @brief Non-Enzyme instantiation for the Aerodynamics model.
 */

#include "AerodynamicsImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      template <typename scalar_type, typename index_type>
      int Aerodynamics<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Aerodynamics: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Aerodynamics<double, long int>;
      template class Aerodynamics<double, size_t>;
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
