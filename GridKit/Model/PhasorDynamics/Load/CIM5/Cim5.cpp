/**
 * @file Cim5.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CIM5 load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cim5Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cim5<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Cim5: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Cim5<double, long int>;
    template class Cim5<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cim5, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
