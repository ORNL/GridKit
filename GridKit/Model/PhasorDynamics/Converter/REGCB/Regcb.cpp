/**
 * @file Regcb.cpp
 * @brief Non-Enzyme instantiation for the REGCB converter model.
 */

#include "RegcbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /**
       * @brief Report that a separate Jacobian is unavailable in the plain build.
       */
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Regcb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Regcb<double, long int>;
      template class Regcb<double, size_t>;
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
