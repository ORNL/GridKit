/**
 * @file Bpagsta.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAGSTA governor model.
 */

#include "BpagstaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Bpagsta<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpagsta: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpagsta<double, long int>;
      template class Bpagsta<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
