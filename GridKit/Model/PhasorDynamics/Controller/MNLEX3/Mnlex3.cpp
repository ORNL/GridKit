/**
 * @file Mnlex3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the MNLEX3 limiter model.
 */

#include "Mnlex3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Mnlex3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Mnlex3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Mnlex3<double, long int>;
      template class Mnlex3<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
