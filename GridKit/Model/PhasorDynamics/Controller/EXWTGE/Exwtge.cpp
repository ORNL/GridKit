/**
 * @file Exwtge.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXWTGE electrical control model.
 */

#include "ExwtgeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Exwtge<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exwtge: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exwtge<double, long int>;
      template class Exwtge<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
