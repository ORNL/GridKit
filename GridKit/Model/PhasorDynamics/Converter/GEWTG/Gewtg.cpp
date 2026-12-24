/**
 * @file Gewtg.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GEWTG converter model.
 */

#include "GewtgImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Gewtg<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Gewtg: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Gewtg<double, long int>;
      template class Gewtg<double, size_t>;
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
