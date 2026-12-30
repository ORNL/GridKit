/**
 * @file Ieeeg3d.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEEG3D governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ieeeg3dImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ieeeg3d<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieeeg3d: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieeeg3d<double, long int>;
      template class Ieeeg3d<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Ieeeg3d, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
