/**
 * @file Mnlex2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the MNLEX2 limiter model.
 */

#include "Mnlex2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Mnlex2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Mnlex2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Mnlex2<double, long int>;
      template class Mnlex2<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
