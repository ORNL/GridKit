/**
 * @file Tgov2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the TGOV2 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Tgov2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Tgov2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Tgov2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Tgov2<double, long int>;
      template class Tgov2<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Tgov2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
