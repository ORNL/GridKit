/**
 * @file Bpagstb.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAGSTB governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpagstbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Bpagstb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpagstb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpagstb<double, long int>;
      template class Bpagstb<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Bpagstb, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
