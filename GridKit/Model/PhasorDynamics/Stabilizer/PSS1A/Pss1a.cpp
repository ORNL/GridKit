/**
 * @file Pss1a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSS1A stabilizer model.
 */

#include "Pss1aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss1a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pss1a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pss1a<double, long int>;
      template class Pss1a<double, size_t>;
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
