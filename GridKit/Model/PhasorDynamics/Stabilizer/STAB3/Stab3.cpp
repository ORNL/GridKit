/**
 * @file Stab3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the STAB3 stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Stab3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Stab3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Stab3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Stab3<double, long int>;
      template class Stab3<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Stab3, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
