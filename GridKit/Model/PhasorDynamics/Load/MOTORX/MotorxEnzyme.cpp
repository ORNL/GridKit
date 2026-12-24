/**
 * @file MotorxEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the MOTORX load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "MotorxImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Motorx<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Motorx<double, long int>;
    template class Motorx<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Motorx, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
