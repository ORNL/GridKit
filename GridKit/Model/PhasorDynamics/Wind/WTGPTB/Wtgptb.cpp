/**
 * @file Wtgptb.cpp
 * @brief Non-Enzyme instantiation for the WTGPTB model.
 */

#include "WtgptbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      template <typename scalar_type, typename index_type>
      int Wtgptb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wtgptb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wtgptb<double, long int>;
      template class Wtgptb<double, size_t>;
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
