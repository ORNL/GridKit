/**
 * @file CmpldwgEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the CMPLDWG load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CmpldwgImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cmpldwg<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Cmpldwg<double, long int>;
    template class Cmpldwg<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cmpldwg, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
