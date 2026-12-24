/**
 * @file LdfrEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the LDFR load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LdfrImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ldfr<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Ldfr<double, long int>;
    template class Ldfr<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Ldfr, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
