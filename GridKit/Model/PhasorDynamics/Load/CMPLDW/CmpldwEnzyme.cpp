/**
 * @file CmpldwEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the CMPLDW load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CmpldwImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cmpldw<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Cmpldw<double, long int>;
    template class Cmpldw<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cmpldw, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
