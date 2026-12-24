/**
 * @file HygovDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the HYGOV governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "HygovImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /**
       * @brief Evaluate DependencyTracking::Variable Jacobian.
       *
       * @note Currently only used for testing.
       *
       * DependencyTracking::Variable stores the Jacobian as dependency maps,
       * updated during calls to evaluateResidual().
       *
       * @return int - error code, 0 = success
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      // Available template instantiations
      template class Hygov<DependencyTracking::Variable, long int>;
      template class Hygov<DependencyTracking::Variable, size_t>;

    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::Hygov, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
