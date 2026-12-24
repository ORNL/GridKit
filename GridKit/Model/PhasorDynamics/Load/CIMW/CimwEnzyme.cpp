/**
 * @file CimwEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the CIMW load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CimwImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cimw<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Cimw<double, long int>;
    template class Cimw<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cimw, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
