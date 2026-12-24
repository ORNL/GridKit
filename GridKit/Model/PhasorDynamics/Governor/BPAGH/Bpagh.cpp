/**
 * @file Bpagh.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAGH governor model.
 */

#include "BpaghImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Bpagh<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpagh: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpagh<double, long int>;
      template class Bpagh<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
