/**
 * @file Wt4t.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT4T power-control model.
 */

#include "Wt4tImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wt4t<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt4t: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt4t<double, long int>;
      template class Wt4t<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
