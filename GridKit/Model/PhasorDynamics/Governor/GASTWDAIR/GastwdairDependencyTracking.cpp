/**
 * @file GastwdairDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GASTWDAIR governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GastwdairImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gastwdair<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Gastwdair<DependencyTracking::Variable, long int>;
      template class Gastwdair<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Gastwdair, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
