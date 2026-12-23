/**
 * @file Wtgta.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WTGTA drive-train model.
 */

#include "WtgtaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wtgta<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wtgta: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wtgta<double, long int>;
      template class Wtgta<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
