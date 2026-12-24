/**
 * @file Cim5ptrEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the CIM5PTR load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cim5ptrImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Cim5ptr<double, long int>;
    template class Cim5ptr<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cim5ptr, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
