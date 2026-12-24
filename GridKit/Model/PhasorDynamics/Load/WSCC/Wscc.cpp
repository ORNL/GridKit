/**
 * @file Wscc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WSCC load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WsccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Wscc<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Wscc: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Wscc<double, long int>;
    template class Wscc<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Wscc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
