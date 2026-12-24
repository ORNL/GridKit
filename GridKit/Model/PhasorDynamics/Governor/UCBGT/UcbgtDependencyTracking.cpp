/**
 * @file UcbgtDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the UCBGT governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "UcbgtImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Ucbgt<DependencyTracking::Variable, long int>;
      template class Ucbgt<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Ucbgt, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
