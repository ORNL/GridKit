/**
 * @file Uel1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the UEL1 limiter model.
 */

#include "Uel1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Uel1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Uel1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Uel1<double, long int>;
      template class Uel1<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
