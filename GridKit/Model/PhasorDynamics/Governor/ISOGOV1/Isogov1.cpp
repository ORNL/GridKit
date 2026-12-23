/**
 * @file Isogov1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ISOGOV1 governor model.
 */

#include "Isogov1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Isogov1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Isogov1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Isogov1<double, long int>;
      template class Isogov1<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
