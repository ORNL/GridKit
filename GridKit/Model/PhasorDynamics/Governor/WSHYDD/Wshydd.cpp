/**
 * @file Wshydd.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WSHYDD governor model.
 */

#include "WshyddImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wshydd<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wshydd: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wshydd<double, long int>;
      template class Wshydd<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
