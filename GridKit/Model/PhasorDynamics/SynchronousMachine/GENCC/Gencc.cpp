/**
 * @file Gencc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GENCC machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gencc<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Gencc: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Gencc<double, long int>;
    template class Gencc<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Gencc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
