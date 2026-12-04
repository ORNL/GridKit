/**
 * @file Ggov1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GGOV1 governor model.
 */

#include "Ggov1Impl.hpp"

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
      int Ggov1<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      // Available template instantiations
      template int Ggov1<DependencyTracking::Variable, long int>::evaluateJacobian();
      template int Ggov1<DependencyTracking::Variable, size_t>::evaluateJacobian();

    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
