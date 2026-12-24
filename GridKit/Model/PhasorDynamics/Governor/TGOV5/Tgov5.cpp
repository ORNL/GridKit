/**
 * @file Tgov5.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the TGOV5 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Tgov5Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Tgov5<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Tgov5: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Tgov5<double, long int>;
      template class Tgov5<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Tgov5, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
