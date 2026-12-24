/**
 * @file Uccpss.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the UCCPSS governor model.
 */

#include "UccpssImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Uccpss<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Uccpss: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Uccpss<double, long int>;
      template class Uccpss<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
