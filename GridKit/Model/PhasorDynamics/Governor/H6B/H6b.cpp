/**
 * @file H6b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the H6B governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "H6bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int H6b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "H6b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class H6b<double, long int>;
      template class H6b<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::H6b, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
