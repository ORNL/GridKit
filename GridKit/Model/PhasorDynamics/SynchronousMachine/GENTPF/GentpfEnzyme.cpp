/**
 * @file GentpfEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the GENTPF machine model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GentpfImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gentpf<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Gentpf<double, long int>;
    template class Gentpf<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Gentpf, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
