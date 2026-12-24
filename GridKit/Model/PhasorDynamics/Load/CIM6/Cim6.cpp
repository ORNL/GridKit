/**
 * @file Cim6.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CIM6 load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cim6Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cim6<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Cim6: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Cim6<double, long int>;
    template class Cim6<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cim6, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
