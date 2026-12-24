/**
 * @file Bpagwtw.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAGWTW governor model.
 */

#include "BpagwtwImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Bpagwtw<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpagwtw: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpagwtw<double, long int>;
      template class Bpagwtw<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
