/**
 * @file Pss2b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSS2B stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pss2bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss2b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pss2b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pss2b<double, long int>;
      template class Pss2b<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Pss2b, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
