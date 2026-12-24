/**
 * @file Oel1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the OEL1 limiter model.
 */

#include "Oel1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Oel1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Oel1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Oel1<double, long int>;
      template class Oel1<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
