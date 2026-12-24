/**
 * @file Uhrsg.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the UHRSG governor model.
 */

#include "UhrsgImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Uhrsg<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Uhrsg: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Uhrsg<double, long int>;
      template class Uhrsg<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
