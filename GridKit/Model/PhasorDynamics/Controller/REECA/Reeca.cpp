/**
 * @file Reeca.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REECA electrical control model.
 */

#include "ReecaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Reeca<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Reeca: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Reeca<double, long int>;
      template class Reeca<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
