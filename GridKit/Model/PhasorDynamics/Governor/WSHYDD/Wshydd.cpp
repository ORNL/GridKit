/**
 * @file Wshydd.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WSHYDD governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WshyddImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wshydd<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wshydd: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wshydd<double, long int>;
      template class Wshydd<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Wshydd, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
