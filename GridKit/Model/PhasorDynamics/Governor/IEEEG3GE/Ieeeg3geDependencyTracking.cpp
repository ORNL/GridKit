/**
 * @file Ieeeg3geDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the IEEEG3GE governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ieeeg3geImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ieeeg3ge<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Ieeeg3ge<DependencyTracking::Variable, long int>;
      template class Ieeeg3ge<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Ieeeg3ge, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
