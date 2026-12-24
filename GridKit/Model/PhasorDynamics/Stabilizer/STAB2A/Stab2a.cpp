/**
 * @file Stab2a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the STAB2A stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Stab2aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Stab2a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Stab2a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Stab2a<double, long int>;
      template class Stab2a<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Stab2a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
