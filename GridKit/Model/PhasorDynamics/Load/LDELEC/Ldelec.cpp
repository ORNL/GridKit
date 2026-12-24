/**
 * @file Ldelec.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the LDELEC load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LdelecImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ldelec<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Ldelec: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Ldelec<double, long int>;
    template class Ldelec<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Ldelec, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
