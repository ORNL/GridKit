/**
 * @file Pss4c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSS4C stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pss4cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss4c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pss4c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pss4c<double, long int>;
      template class Pss4c<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Pss4c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
