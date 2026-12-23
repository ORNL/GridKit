/**
 * @file Cstatt.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CSTATT converter model.
 */

#include "CstattImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Cstatt<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Cstatt: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Cstatt<double, long int>;
      template class Cstatt<double, size_t>;
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
