/**
 * @file Exwtg1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXWTG1 rotor-resistance control model.
 */

#include "Exwtg1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Exwtg1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exwtg1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exwtg1<double, long int>;
      template class Exwtg1<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
