/**
 * @file Cim6Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the CIM6 load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cim6Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cim6<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Cim6<double, long int>;
    template class Cim6<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cim6, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
