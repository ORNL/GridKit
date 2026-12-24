/**
 * @file Wshygp.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WSHYGP governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WshygpImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wshygp<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wshygp: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wshygp<double, long int>;
      template class Wshygp<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Wshygp, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
