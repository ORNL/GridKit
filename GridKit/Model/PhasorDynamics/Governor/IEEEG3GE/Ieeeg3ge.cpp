/**
 * @file Ieeeg3ge.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEEG3GE governor model.
 */

#include "Ieeeg3geImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ieeeg3ge<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieeeg3ge: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieeeg3ge<double, long int>;
      template class Ieeeg3ge<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
