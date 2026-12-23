/**
 * @file Hyg3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the HYG3 governor model.
 */

#include "Hyg3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Hyg3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Hyg3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Hyg3<double, long int>;
      template class Hyg3<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
