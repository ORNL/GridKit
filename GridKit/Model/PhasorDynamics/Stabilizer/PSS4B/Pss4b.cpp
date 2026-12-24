/**
 * @file Pss4b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSS4B stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pss4bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss4b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pss4b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pss4b<double, long int>;
      template class Pss4b<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Pss4b, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
