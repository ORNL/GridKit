/**
 * @file Cmpldw.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CMPLDW load model.
 */

#include "CmpldwImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cmpldw<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Cmpldw: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Cmpldw<double, long int>;
    template class Cmpldw<double, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
