/**
 * @file Cmld.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CMLD load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CmldImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cmld<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Cmld: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Cmld<double, long int>;
    template class Cmld<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cmld, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
