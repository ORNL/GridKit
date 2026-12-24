/**
 * @file Stcon.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the STCON converter model.
 */

#include "StconImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Stcon<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Stcon: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Stcon<double, long int>;
      template class Stcon<double, size_t>;
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
