/**
 * @file Ccbt1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CCBT1 governor model.
 */

#include "Ccbt1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ccbt1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ccbt1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ccbt1<double, long int>;
      template class Ccbt1<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
