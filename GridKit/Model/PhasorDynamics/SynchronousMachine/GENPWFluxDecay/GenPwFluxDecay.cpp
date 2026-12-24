/**
 * @file GenPwFluxDecay.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GENPWFluxDecay machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenPwFluxDecayImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int GenPwFluxDecay<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "GenPwFluxDecay: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class GenPwFluxDecay<double, long int>;
    template class GenPwFluxDecay<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<GenPwFluxDecay, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
