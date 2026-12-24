/**
 * @file Lcfb1pti.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the LCFB1PTI turbine load model.
 */

#include "Lcfb1ptiImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Lcfb1pti<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Lcfb1pti: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Lcfb1pti<double, long int>;
      template class Lcfb1pti<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
