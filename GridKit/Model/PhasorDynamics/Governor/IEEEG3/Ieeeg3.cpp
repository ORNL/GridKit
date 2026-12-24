/**
 * @file Ieeeg3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEEG3 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ieeeg3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ieeeg3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieeeg3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieeeg3<double, long int>;
      template class Ieeeg3<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Ieeeg3, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
