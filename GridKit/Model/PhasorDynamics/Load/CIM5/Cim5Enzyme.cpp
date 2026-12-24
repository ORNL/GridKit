/**
 * @file Cim5Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the CIM5 load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cim5Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cim5<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Cim5<double, long int>;
    template class Cim5<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cim5, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
