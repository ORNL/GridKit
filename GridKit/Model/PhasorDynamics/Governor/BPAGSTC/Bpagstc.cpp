/**
 * @file Bpagstc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAGSTC governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpagstcImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Bpagstc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpagstc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpagstc<double, long int>;
      template class Bpagstc<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Bpagstc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
