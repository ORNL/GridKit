/**
 * @file IeelDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the IEEL load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "IeelImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ieel<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Ieel<DependencyTracking::Variable, long int>;
    template class Ieel<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Ieel, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
