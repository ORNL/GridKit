/**
 * @file Stab4.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the STAB4 stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Stab4Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Stab4<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Stab4: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Stab4<double, long int>;
      template class Stab4<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Stab4, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
