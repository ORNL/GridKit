/**
 * @file Cim5ptr.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CIM5PTR load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cim5ptrImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Cim5ptr: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Cim5ptr<double, long int>;
    template class Cim5ptr<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cim5ptr, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
