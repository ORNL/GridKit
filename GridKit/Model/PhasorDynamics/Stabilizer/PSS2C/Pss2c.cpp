/**
 * @file Pss2c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSS2C stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pss2cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss2c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pss2c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pss2c<double, long int>;
      template class Pss2c<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Pss2c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
