/**
 * @file Ldvfda.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the LDVFDA load model.
 */

#include "LdvfdaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ldvfda<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Ldvfda: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Ldvfda<double, long int>;
    template class Ldvfda<double, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
