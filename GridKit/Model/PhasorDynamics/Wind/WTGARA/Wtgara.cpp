/**
 * @file Wtgara.cpp
 * @brief Non-Enzyme instantiation for the WTGARA model.
 */

#include "WtgaraImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wtgara: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wtgara<double, long int>;
      template class Wtgara<double, size_t>;
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
