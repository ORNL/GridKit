/**
 * @file Ucbgt.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the UCBGT governor model.
 */

#include "UcbgtImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ucbgt: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ucbgt<double, long int>;
      template class Ucbgt<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
