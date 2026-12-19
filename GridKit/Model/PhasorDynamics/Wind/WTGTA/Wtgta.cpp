/**
 * @file Wtgta.cpp
 * @brief Non-Enzyme instantiation for the WTGTA model.
 */

#include "WtgtaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      template <typename scalar_type, typename index_type>
      int Wtgta<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wtgta: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wtgta<double, long int>;
      template class Wtgta<double, size_t>;
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
