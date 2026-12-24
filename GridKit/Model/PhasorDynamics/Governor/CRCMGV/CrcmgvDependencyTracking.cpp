/**
 * @file CrcmgvDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CRCMGV governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CrcmgvImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Crcmgv<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Crcmgv<DependencyTracking::Variable, long int>;
      template class Crcmgv<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Crcmgv, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
