/**
 * @file Reece.cpp
 * @brief Non-Enzyme instantiation for the REECE model.
 */

#include "ReeceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /**
       * @brief Report that a separate Jacobian is unavailable in the plain-real build.
       */
      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Reece: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Reece<double, long int>;
      template class Reece<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
