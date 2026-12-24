/**
 * @file Wtdta1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WTDTA1 drive-train model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wtdta1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wtdta1<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wtdta1<DependencyTracking::Variable, long int>;
      template class Wtdta1<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Wtdta1, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
