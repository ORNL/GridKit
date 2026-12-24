/**
 * @file GenPwFluxDecayEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the GENPWFluxDecay machine model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenPwFluxDecayImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int GenPwFluxDecay<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class GenPwFluxDecay<double, long int>;
    template class GenPwFluxDecay<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<GenPwFluxDecay, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
