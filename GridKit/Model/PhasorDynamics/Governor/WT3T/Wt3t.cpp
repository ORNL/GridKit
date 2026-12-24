/**
 * @file Wt3t.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT3T drive-train model.
 */

#include "Wt3tImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wt3t<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt3t: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt3t<double, long int>;
      template class Wt3t<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
