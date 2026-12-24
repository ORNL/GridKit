/**
 * @file Ieesgod.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEESGOD governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "IeesgodImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ieesgod<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieesgod: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieesgod<double, long int>;
      template class Ieesgod<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Ieesgod, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
