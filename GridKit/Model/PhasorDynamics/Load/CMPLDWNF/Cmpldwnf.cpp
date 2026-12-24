/**
 * @file Cmpldwnf.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CMPLDWNF load model.
 */

#include "CmpldwnfImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cmpldwnf<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Cmpldwnf: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Cmpldwnf<double, long int>;
    template class Cmpldwnf<double, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
