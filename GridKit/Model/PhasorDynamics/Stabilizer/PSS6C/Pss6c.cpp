/**
 * @file Pss6c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSS6C stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pss6cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss6c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pss6c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pss6c<double, long int>;
      template class Pss6c<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Pss6c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
