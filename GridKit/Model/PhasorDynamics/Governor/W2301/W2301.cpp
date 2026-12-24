/**
 * @file W2301.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the W2301 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "W2301Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int W2301<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "W2301: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class W2301<double, long int>;
      template class W2301<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::W2301, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
