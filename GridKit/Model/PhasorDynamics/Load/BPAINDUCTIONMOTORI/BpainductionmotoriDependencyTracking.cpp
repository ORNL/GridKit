/**
 * @file BpainductionmotoriDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the BPAINDUCTIONMOTORI load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpainductionmotoriImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Bpainductionmotori<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Bpainductionmotori<DependencyTracking::Variable, long int>;
    template class Bpainductionmotori<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Bpainductionmotori, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
