/**
 * @file BpainductionmotoriEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the BPAINDUCTIONMOTORI load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpainductionmotoriImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Bpainductionmotori<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Bpainductionmotori<double, long int>;
    template class Bpainductionmotori<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Bpainductionmotori, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
