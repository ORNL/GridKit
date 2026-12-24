/**
 * @file Ieesgod.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEESGOD governor model.
 */

#include "IeesgodImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ieesgod<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieesgod: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieesgod<double, long int>;
      template class Ieesgod<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
