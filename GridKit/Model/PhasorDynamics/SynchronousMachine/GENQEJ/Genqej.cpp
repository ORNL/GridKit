/**
 * @file Genqej.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GENQEJ machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenqejImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Genqej<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Genqej: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Genqej<double, long int>;
    template class Genqej<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Genqej, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
