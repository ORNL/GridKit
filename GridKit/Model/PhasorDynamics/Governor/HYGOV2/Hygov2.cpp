/**
 * @file Hygov2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the HYGOV2 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Hygov2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Hygov2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Hygov2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Hygov2<double, long int>;
      template class Hygov2<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Hygov2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
