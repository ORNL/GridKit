/**
 * @file Cimtr2Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the CIMTR2 motor model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cimtr2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cimtr2<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Cimtr2<double, long int>;
    template class Cimtr2<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cimtr2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
