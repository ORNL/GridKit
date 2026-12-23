/**
 * @file Wehgov.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WEHGOV governor model.
 */

#include "WehgovImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wehgov<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wehgov: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wehgov<double, long int>;
      template class Wehgov<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
