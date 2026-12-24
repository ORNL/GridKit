/**
 * @file Gast2aair.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GAST2AAIR governor model.
 */

#include "Gast2aairImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gast2aair<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Gast2aair: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Gast2aair<double, long int>;
      template class Gast2aair<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
