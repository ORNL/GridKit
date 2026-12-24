/**
 * @file H6e.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the H6E governor model.
 */

#include "H6eImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int H6e<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "H6e: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class H6e<double, long int>;
      template class H6e<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
