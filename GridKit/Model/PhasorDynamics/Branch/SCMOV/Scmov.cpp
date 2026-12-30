/**
 * @file Scmov.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the SCMOV branch model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ScmovImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Scmov<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Scmov: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Scmov<double, long int>;
    template class Scmov<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Scmov, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
