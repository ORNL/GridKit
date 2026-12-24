/**
 * @file Bbgov1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BBGOV1 governor model.
 */

#include "Bbgov1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Bbgov1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bbgov1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bbgov1<double, long int>;
      template class Bbgov1<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
