/**
 * @file Wndtrb.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WNDTRB governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WndtrbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wndtrb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wndtrb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wndtrb<double, long int>;
      template class Wndtrb<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Wndtrb, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
