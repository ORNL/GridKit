/**
 * @file Wndtge.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WNDTGE governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WndtgeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wndtge: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wndtge<double, long int>;
      template class Wndtge<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Wndtge, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
