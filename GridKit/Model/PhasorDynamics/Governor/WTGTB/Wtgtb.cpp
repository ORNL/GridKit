/**
 * @file Wtgtb.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WTGTB drive-train model.
 */

#include "WtgtbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wtgtb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wtgtb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wtgtb<double, long int>;
      template class Wtgtb<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
