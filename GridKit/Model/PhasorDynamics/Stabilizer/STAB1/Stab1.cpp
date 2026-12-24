/**
 * @file Stab1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the STAB1 stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Stab1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Stab1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Stab1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Stab1<double, long int>;
      template class Stab1<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Stab1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
