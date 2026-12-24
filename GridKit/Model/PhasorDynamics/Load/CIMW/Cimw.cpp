/**
 * @file Cimw.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CIMW load model.
 */

#include "CimwImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cimw<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Cimw: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Cimw<double, long int>;
    template class Cimw<double, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
