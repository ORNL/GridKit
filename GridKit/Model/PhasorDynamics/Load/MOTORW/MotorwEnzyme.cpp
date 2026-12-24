/**
 * @file MotorwEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the MOTORW load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "MotorwImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Motorw<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Motorw<double, long int>;
    template class Motorw<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Motorw, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
