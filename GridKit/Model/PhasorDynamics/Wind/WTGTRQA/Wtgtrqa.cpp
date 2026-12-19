/**
 * @file Wtgtrqa.cpp
 * @brief Non-Enzyme instantiation for the WTGTRQA model.
 */

#include "WtgtrqaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wtgtrqa: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wtgtrqa<double, long int>;
      template class Wtgtrqa<double, size_t>;
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
