/**
 * @file WpidhyDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WPIDHY governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WpidhyImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wpidhy<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wpidhy<DependencyTracking::Variable, long int>;
      template class Wpidhy<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Wpidhy, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
