/**
 * @file Pidgov.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PIDGOV governor model.
 */

#include "PidgovImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Pidgov<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pidgov: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pidgov<double, long int>;
      template class Pidgov<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
