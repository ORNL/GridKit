/**
 * @file Pf1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PF1 power factor controller model.
 */

#include "Pf1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Pf1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pf1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pf1<double, long int>;
      template class Pf1<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
