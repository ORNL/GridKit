/**
 * @file Scl1c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the SCL1C limiter model.
 */

#include "Scl1cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Scl1c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Scl1c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Scl1c<double, long int>;
      template class Scl1c<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
