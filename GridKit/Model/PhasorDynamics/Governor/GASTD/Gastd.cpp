/**
 * @file Gastd.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GASTD governor model.
 */

#include "GastdImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gastd<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Gastd: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Gastd<double, long int>;
      template class Gastd<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
