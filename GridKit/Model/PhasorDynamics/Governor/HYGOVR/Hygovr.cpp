/**
 * @file Hygovr.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the HYGOVR governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "HygovrImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Hygovr<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Hygovr: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Hygovr<double, long int>;
      template class Hygovr<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Hygovr, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
