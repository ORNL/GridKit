/**
 * @file Ptist3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PTIST3 stabilizer model.
 */

#include "Ptist3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Ptist3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ptist3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ptist3<double, long int>;
      template class Ptist3<double, size_t>;
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
