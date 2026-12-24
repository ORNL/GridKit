/**
 * @file Pss3b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSS3B stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pss3bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss3b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pss3b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pss3b<double, long int>;
      template class Pss3b<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Pss3b, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
