/**
 * @file LdvfdaEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the LDVFDA load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LdvfdaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ldvfda<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Ldvfda<double, long int>;
    template class Ldvfda<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Ldvfda, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
