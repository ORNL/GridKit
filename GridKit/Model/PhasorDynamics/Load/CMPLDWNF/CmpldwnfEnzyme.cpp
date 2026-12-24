/**
 * @file CmpldwnfEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the CMPLDWNF load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CmpldwnfImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cmpldwnf<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Cmpldwnf<double, long int>;
    template class Cmpldwnf<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cmpldwnf, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
