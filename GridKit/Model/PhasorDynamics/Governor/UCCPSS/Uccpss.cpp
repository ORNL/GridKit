/**
 * @file Uccpss.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the UCCPSS governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "UccpssImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Uccpss<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Uccpss: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Uccpss<double, long int>;
      template class Uccpss<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Uccpss, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
