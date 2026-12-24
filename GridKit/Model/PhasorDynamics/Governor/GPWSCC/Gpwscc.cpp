/**
 * @file Gpwscc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GPWSCC governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GpwsccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gpwscc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Gpwscc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Gpwscc<double, long int>;
      template class Gpwscc<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Gpwscc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
