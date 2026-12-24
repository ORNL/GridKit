/**
 * @file GentpjEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the GENTPJ machine model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GentpjImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gentpj<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Gentpj<double, long int>;
    template class Gentpj<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Gentpj, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
