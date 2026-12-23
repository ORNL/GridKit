/**
 * @file Turczt.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the TURCZT governor model.
 */

#include "TurcztImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Turczt<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Turczt: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Turczt<double, long int>;
      template class Turczt<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
