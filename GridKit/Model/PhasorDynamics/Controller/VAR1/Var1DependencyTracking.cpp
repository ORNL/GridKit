/**
 * @file Var1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the VAR1 var controller model.
 */

#include "Var1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /**
       * @brief Assemble the Jacobian from the dependency maps
       *
       * @note Currently only used for testing.
       */
      template <typename scalar_type, typename index_type>
      int Var1<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      template class Var1<DependencyTracking::Variable, long int>;
      template class Var1<DependencyTracking::Variable, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
