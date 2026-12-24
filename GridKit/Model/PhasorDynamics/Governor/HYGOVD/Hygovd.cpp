/**
 * @file Hygovd.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the HYGOVD governor model.
 */

#include "HygovdImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Hygovd<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Hygovd: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Hygovd<double, long int>;
      template class Hygovd<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
