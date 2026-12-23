/**
 * @file Ieeeg3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEEG3 governor model.
 */

#include "Ieeeg3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ieeeg3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieeeg3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieeeg3<double, long int>;
      template class Ieeeg3<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
