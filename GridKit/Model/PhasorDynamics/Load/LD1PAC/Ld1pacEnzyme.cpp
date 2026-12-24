/**
 * @file Ld1pacEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the LD1PAC load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ld1pacImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ld1pac<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Ld1pac<double, long int>;
    template class Ld1pac<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Ld1pac, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
