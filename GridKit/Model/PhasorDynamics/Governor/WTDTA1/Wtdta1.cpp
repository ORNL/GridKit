/**
 * @file Wtdta1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WTDTA1 drive-train model.
 */

#include "Wtdta1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wtdta1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wtdta1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wtdta1<double, long int>;
      template class Wtdta1<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
