/**
 * @file Extl.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXTL load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ExtlImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Extl<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Extl: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Extl<double, long int>;
    template class Extl<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Extl, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
