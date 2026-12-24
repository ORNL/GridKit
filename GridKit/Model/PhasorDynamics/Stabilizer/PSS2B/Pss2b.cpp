/**
 * @file Pss2b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSS2B stabilizer model.
 */

#include "Pss2bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss2b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pss2b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pss2b<double, long int>;
      template class Pss2b<double, size_t>;
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
