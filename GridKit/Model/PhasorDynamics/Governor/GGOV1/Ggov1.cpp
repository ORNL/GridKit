/**
 * @file Ggov1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GGOV1 governor model.
 */

#include "Ggov1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /**
       * @brief Report that a separate Jacobian is unavailable in the plain-real build.
       */
      template <typename scalar_type, typename index_type>
      int Ggov1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ggov1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template int Ggov1<double, long int>::evaluateJacobian();
      template int Ggov1<double, size_t>::evaluateJacobian();
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
