/**
 * @file Hrsgsimple.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the HRSGSimple governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "HrsgsimpleImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Hrsgsimple<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Hrsgsimple: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Hrsgsimple<double, long int>;
      template class Hrsgsimple<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Hrsgsimple, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
