/**
 * @file Wt12t1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT12T1 drive-train model.
 */

#include "Wt12t1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wt12t1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt12t1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt12t1<double, long int>;
      template class Wt12t1<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
