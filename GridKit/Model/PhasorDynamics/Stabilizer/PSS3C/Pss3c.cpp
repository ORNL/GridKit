/**
 * @file Pss3c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PSS3C stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pss3cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pss3c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pss3c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pss3c<double, long int>;
      template class Pss3c<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Pss3c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
