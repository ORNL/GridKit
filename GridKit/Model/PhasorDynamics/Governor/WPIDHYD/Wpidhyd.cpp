/**
 * @file Wpidhyd.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WPIDHYD governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WpidhydImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wpidhyd<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wpidhyd: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wpidhyd<double, long int>;
      template class Wpidhyd<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Wpidhyd, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
