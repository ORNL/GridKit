/**
 * @file Genqec.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GENQEC machine model.
 */

#include "GenqecImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Genqec<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Genqec: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Genqec<double, long int>;
    template class Genqec<double, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
