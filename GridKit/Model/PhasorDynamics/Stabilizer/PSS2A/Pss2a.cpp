/**
 * @file Pss2a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSS2A stabilizer model.
 */

#include "Pss2aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss2a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pss2a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pss2a<double, long int>;
      template class Pss2a<double, size_t>;
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
