/**
 * @file Psssb.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSSSB stabilizer model.
 */

#include "PsssbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Psssb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Psssb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Psssb<double, long int>;
      template class Psssb<double, size_t>;
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
