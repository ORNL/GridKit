/**
 * @file GasLoad.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 */

#include "GasLoadImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Gas
    {
      /**
       * @brief Jacobian evaluation not implemented
       *
       * @return int - error code, 0 = success
       */
      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "GasLoad: Jacobian evaluation is not implemented\n";

        return 0;
      }

      // Available template instantiations
      template class GasLoad<double, long int>;
      template class GasLoad<double, size_t>;
    } // namespace Gas
  } // namespace PhasorDynamics
} // namespace GridKit
