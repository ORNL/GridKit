/**
 * @file Bpatypelb.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPATYPELB load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpatypelbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Bpatypelb<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Bpatypelb: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Bpatypelb<double, long int>;
    template class Bpatypelb<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Bpatypelb, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
