/**
 * @file TurcztDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the TURCZT governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "TurcztImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Turczt<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Turczt<DependencyTracking::Variable, long int>;
      template class Turczt<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Turczt, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
