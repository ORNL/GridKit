/**
 * @file Pss5c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSS5C stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pss5cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss5c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pss5c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pss5c<double, long int>;
      template class Pss5c<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Pss5c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
