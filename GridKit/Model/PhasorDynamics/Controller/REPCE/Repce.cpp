/**
 * @file Repce.cpp
 * @brief Non-Enzyme instantiation for the REPCE model.
 */

#include "RepceImpl.hpp"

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
      int Repce<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Repce: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Repce<double, long int>;
      template class Repce<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
