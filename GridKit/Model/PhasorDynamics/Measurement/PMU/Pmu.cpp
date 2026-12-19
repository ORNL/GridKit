/**
 * @file Pmu.cpp
 * @brief Non-Enzyme instantiation for the PMU model.
 */

#include "PmuImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Measurement
    {
      template <typename scalar_type, typename index_type>
      int Pmu<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pmu: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pmu<double, long int>;
      template class Pmu<double, size_t>;
    } // namespace Measurement
  } // namespace PhasorDynamics
} // namespace GridKit
