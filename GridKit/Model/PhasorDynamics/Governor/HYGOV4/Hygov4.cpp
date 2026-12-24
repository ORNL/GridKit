/**
 * @file Hygov4.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the HYGOV4 governor model.
 */

#include "Hygov4Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Hygov4<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Hygov4: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Hygov4<double, long int>;
      template class Hygov4<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
