/**
 * @file Pss7c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSS7C stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pss7cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss7c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pss7c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pss7c<double, long int>;
      template class Pss7c<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Pss7c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
