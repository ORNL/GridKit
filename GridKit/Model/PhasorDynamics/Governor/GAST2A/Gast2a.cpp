/**
 * @file Gast2a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GAST2A governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Gast2aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gast2a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Gast2a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Gast2a<double, long int>;
      template class Gast2a<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Gast2a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
