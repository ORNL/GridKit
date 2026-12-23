/**
 * @file Lcfb1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the LCFB1 turbine load model.
 */

#include "Lcfb1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Lcfb1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Lcfb1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Lcfb1<double, long int>;
      template class Lcfb1<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
